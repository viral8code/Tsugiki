using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 長いリードの 5' 端の積み上がりから、配列の形 (環状、末端反復、線状) と端を決める
    /// </summary>
    /// <remarks>
    /// 考え方は短いリードの側 (<see cref="CircularGenomeResolver"/>) と同じで、分子の端を読んだリードは 5' 端が一点に積み上がる。
    /// 長いリードは端の数塩基が欠けたり、途中で切れた分子が多かったりするので、前後 50 塩基をまとめて数え、その中で最も多い位置を端にする。
    /// </remarks>
    internal static class LongReadTopology
    {
        #region 定数

        /// <summary>
        /// 1 つの端とみなす、位置の前後の幅
        /// </summary>
        private const int C_端の幅 = 50;

        /// <summary>
        /// 別の積み上がりとみなす、位置の隔たり
        /// </summary>
        private const int C_別の端の隔たり = 200;

        /// <summary>
        /// 深さの段差とみなす、中央の深さに対する倍率
        /// </summary>
        private const double C_段差の倍率 = 1.6D;

        /// <summary>
        /// 深さの段差とみなす長さの下限
        /// </summary>
        private const int C_段差の長さの下限 = 100;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 位置ごとの 5' 端の数から、積み上がりの位置を返す
        /// </summary>
        /// <param name="p_数">位置ごとの数</param>
        /// <param name="p_Is環">環の上の位置か</param>
        /// <param name="p_密度">1 塩基あたりの 5' 端の数の平均 (配列の一部だけを探すときに全体の値を渡す。null なら p_数 の平均)</param>
        /// <returns>積み上がりの位置、なければ null</returns>
        public static int? Get_端の位置(long[] p_数, bool p_Is環, double? p_密度 = null)
        {
            var l_長さ = p_数.Length;
            if (l_長さ <= 2 * C_別の端の隔たり)
            {
                return null;
            }

            var l_窓 = new long[l_長さ];
            var l_合計 = p_数.Sum();
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                for (var l_差 = -C_端の幅; l_差 <= C_端の幅; l_差++)
                {
                    var l_番 = l_位置 + l_差;
                    if (p_Is環)
                    {
                        l_番 = (l_番 + l_長さ) % l_長さ;
                    }

                    if (l_番 >= 0 && l_番 < l_長さ)
                    {
                        l_窓[l_位置] += p_数[l_番];
                    }
                }
            }

            var l_最大の位置 = 0;
            for (var l_位置 = 1; l_位置 < l_長さ; l_位置++)
            {
                if (l_窓[l_位置] > l_窓[l_最大の位置])
                {
                    l_最大の位置 = l_位置;
                }
            }

            var l_2番目 = 0L;
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                var l_隔たり = Math.Abs(l_位置 - l_最大の位置);
                if (p_Is環)
                {
                    l_隔たり = Math.Min(l_隔たり, l_長さ - l_隔たり);
                }

                if (l_隔たり > C_別の端の隔たり)
                {
                    l_2番目 = Math.Max(l_2番目, l_窓[l_位置]);
                }
            }

            var l_最大 = l_窓[l_最大の位置];
            var l_平均 = (p_密度 ?? ((double)l_合計 / l_長さ)) * ((2 * C_端の幅) + 1);
            if (l_最大 < CircularGenomeResolver.C_積み上がりの最小数 || l_最大 < CircularGenomeResolver.C_積み上がりの倍率 * l_平均 || l_最大 < CircularGenomeResolver.C_2番目に対する倍率 * l_2番目)
            {
                return null;
            }

            var l_最多 = l_最大の位置;
            for (var l_差 = -C_端の幅; l_差 <= C_端の幅; l_差++)
            {
                var l_番 = p_Is環 ? (l_最大の位置 + l_差 + l_長さ) % l_長さ : l_最大の位置 + l_差;
                if (l_番 >= 0 && l_番 < l_長さ && p_数[l_番] > p_数[l_最多])
                {
                    l_最多 = l_番;
                }
            }

            return l_最多;
        }

        /// <summary>
        /// 環の 1 周の形を、両鎖の端の積み上がりと深さから決める
        /// </summary>
        /// <param name="p_本体">環の 1 周</param>
        /// <param name="p_順鎖">位置ごとの、順鎖のリードの 5' 端の数</param>
        /// <param name="p_逆鎖">位置ごとの、逆鎖のリードの 5' 端の数</param>
        /// <param name="p_深さ">位置ごとの深さ</param>
        /// <returns>形を決めた配列</returns>
        public static 形を決めた配列 Get_形を決めた環(string p_本体, long[] p_順鎖, long[] p_逆鎖, int[] p_深さ)
        {
            var l_周長 = p_本体.Length;
            var l_左端 = Get_端の位置(p_順鎖, p_Is環: true);
            var l_右端 = Get_端の位置(p_逆鎖, p_Is環: true);
            if (l_左端 is { } l_a && l_右端 is { } l_c)
            {
                var l_回転済み = string.Concat(p_本体.AsSpan(l_a), p_本体.AsSpan(0, l_a));
                var l_反復長 = (l_c - l_a + 1 + l_周長) % l_周長;
                if (l_反復長 == 0 || l_反復長 >= l_周長 - C_端の幅)
                {
                    return new 形を決めた配列(l_回転済み, 配列の形.線状);
                }

                return l_反復長 * 2 <= l_周長 ? new 形を決めた配列(l_回転済み + l_回転済み[..l_反復長], 配列の形.末端反復, l_反復長) : new 形を決めた配列(p_本体, 配列の形.保留);
            }

            // 強い積み上がりがあるのに 1 か所に絞れない鎖があれば、分子の端があるのに位置が分からないので、環状とは決めない
            if ((l_左端 is null && Has強い山(p_順鎖)) || (l_右端 is null && Has強い山(p_逆鎖)))
            {
                return new 形を決めた配列(p_本体, 配列の形.保留);
            }

            // 端が 1 つも積み上がらないのに深さに段があれば、端の残らない作り方で末端反復が潰れているのかもしれないので、環状とは決めない
            return l_左端 is null && l_右端 is null && Has深さの段差(p_深さ)
                ? new 形を決めた配列(p_本体, 配列の形.保留)
                : new 形を決めた配列(p_本体, 配列の形.環状);
        }

        /// <summary>
        /// 平均より桁違いに多い 5' 端の集まる所があるか (1 か所に絞れるかは問わない)
        /// </summary>
        /// <param name="p_数">位置ごとの数</param>
        /// <returns>あれば真</returns>
        public static bool Has強い山(long[] p_数)
        {
            var l_長さ = p_数.Length;
            var l_幅 = (2 * C_端の幅) + 1;
            if (l_長さ <= 2 * l_幅)
            {
                return false;
            }

            var l_合計 = p_数.Sum();
            var l_下限 = Math.Max(CircularGenomeResolver.C_積み上がりの最小数, CircularGenomeResolver.C_積み上がりの倍率 * l_合計 * l_幅 / l_長さ);
            var l_窓 = 0L;
            for (var l_位置 = 0; l_位置 < l_長さ + l_幅; l_位置++)
            {
                l_窓 += p_数[l_位置 % l_長さ];
                if (l_位置 >= l_幅)
                {
                    l_窓 -= p_数[(l_位置 - l_幅) % l_長さ];
                }

                if (l_窓 >= l_下限)
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 中央の深さより明らかに深い区間があるか (環の継ぎ目を跨ぐ区間も見る)
        /// </summary>
        /// <param name="p_深さ">位置ごとの深さ</param>
        /// <returns>あれば真</returns>
        public static bool Has深さの段差(int[] p_深さ)
        {
            if (p_深さ.Length == 0)
            {
                return false;
            }

            var l_順 = p_深さ.Order().ToArray();
            var l_下限 = C_段差の倍率 * l_順[l_順.Length / 2];
            var l_続き = 0;
            for (var l_番 = 0; l_番 < p_深さ.Length + C_段差の長さの下限; l_番++)
            {
                l_続き = p_深さ[l_番 % p_深さ.Length] >= l_下限 && l_下限 > 0D ? l_続き + 1 : 0;
                if (l_続き >= C_段差の長さの下限)
                {
                    return true;
                }
            }

            return false;
        }

        #endregion
    }
}
