using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 長い配列の離れた 2 か所を直に続けただけの短い配列に、元の場所の印を付ける (配列は変えない)
    /// </summary>
    /// <remarks>
    /// コロナウイルスのサブゲノム RNA の継ぎ目や PCR のキメラのうち、本道の枝として刈られず、別の短い配列として残ったものに付ける。
    /// どちらの由来かは決めない。分節や株の続きの配列を誤って指さないよう、2 か所とも長い配列の内側にあるときだけ付ける。
    /// </remarks>
    internal static class JunctionMarker
    {
        #region 定数

        /// <summary>
        /// 印を付ける配列の長さの上限
        /// </summary>
        public const int C_短い配列の上限 = 1_000;

        /// <summary>
        /// 元の場所を探す長い配列の、短い配列に対する長さの倍率の下限
        /// </summary>
        public const int C_長さの倍率 = 5;

        /// <summary>
        /// 場所を探す目印の長さ
        /// </summary>
        public const int C_目印の長さ = 15;

        /// <summary>
        /// 継ぎ目の両側に、それぞれ要る長さ
        /// </summary>
        public const int C_片側の最短 = 20;

        /// <summary>
        /// 継ぎ目の両側を合わせて、短い配列に占める割合の下限 (よく似た別の遺伝子の配列は、短い所だけが当たる)
        /// </summary>
        public const double C_当たる割合 = 0.5D;

        /// <summary>
        /// 1 つの並びとみるずれの上限 (これ以下は、挿入や欠失とみる)
        /// </summary>
        public const int C_並びのずれの上限 = 50;

        /// <summary>
        /// 継ぎ目の片側が、もう片側の並びの続きともこの割合以上合うなら、塩基の違う続きの配列とみる (回文に近い配列の少数派は、逆向きの所に当たる)
        /// </summary>
        public const double C_続きとみる一致 = 0.6D;

        /// <summary>
        /// 長い配列に対する深さの上限
        /// </summary>
        public const double C_深さの上限 = 0.5D;

        #endregion

        #region 型

        /// <summary>
        /// 短い配列の中で、長い配列の 1 か所に続けて当たる区間
        /// </summary>
        /// <param name="A_長い番号">長い配列の番号 (0 から)</param>
        /// <param name="A_Is逆">短い配列の向きが、長い配列と逆か</param>
        /// <param name="A_始まり">短い配列での始まり</param>
        /// <param name="A_終わり">短い配列での終わり (含まない)</param>
        /// <param name="A_頭の位置">始まりの塩基の、長い配列での位置 (0 から)</param>
        /// <param name="A_末尾の位置">終わりの塩基の、長い配列での位置 (0 から)</param>
        private sealed record 区間(int A_長い番号, bool A_Is逆, int A_始まり, int A_終わり, int A_頭の位置, int A_末尾の位置);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 離れた 2 か所を続けた短い配列に印を付ける
        /// </summary>
        /// <param name="p_配列群">書き出す配列群 (番号の決まった後)</param>
        /// <returns>印を付けた配列群 (並びは元のまま)</returns>
        public static List<形を決めた配列> Get_印を付けた配列群(List<形を決めた配列> p_配列群)
        {
            var l_場所 = Get_目印の場所(p_配列群);
            return l_場所.Count == 0 ? p_配列群 : [.. p_配列群.Select(x => Is短い本体(x) && Get_継ぎ目(x, p_配列群, l_場所) is { } l_印 ? x with { A_継ぎ目 = l_印 } : x)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 印を付ける相手になりうる短い配列か
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>少数側でも枝でもない、形の決まらない短い配列で、深さが分かれば true</returns>
        private static bool Is短い本体(形を決めた配列 p_配列)
        {
            return p_配列.A_配列.Length is >= 2 * C_片側の最短 and <= C_短い配列の上限 && p_配列.A_形 == 配列の形.断片 && p_配列.A_少数側 is null && p_配列.A_変異の枝 is null && p_配列.A_混入 is { A_相対深さ: not null };
        }

        /// <summary>
        /// 混入を疑わない長い配列の目印と、その場所を集める
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <returns>詰めた値 → 配列の番号と位置 (2 か所以上に出る目印は、番号を負にする)</returns>
        private static Dictionary<ulong, (int A_番号, int A_位置)> Get_目印の場所(List<形を決めた配列> p_配列群)
        {
            Dictionary<ulong, (int A_番号, int A_位置)> l_場所 = new(KmerComparer.S_共通);
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                var l_配列 = p_配列群[l_番号];
                if (l_配列.A_配列.Length <= C_短い配列の上限 || l_配列.A_少数側 is not null || l_配列.A_混入 is not { A_相対深さ: not null, A_Is混入の疑い: false })
                {
                    continue;
                }

                for (var l_位置 = 0; l_位置 + C_目印の長さ <= l_配列.A_配列.Length; l_位置++)
                {
                    if (ReadStartCounter.Get_詰めた値(l_配列.A_配列, l_位置, C_目印の長さ) is { } l_値 && !l_場所.TryAdd(l_値, (l_番号, l_位置)))
                    {
                        l_場所[l_値] = (-1, 0);
                    }
                }
            }

            return l_場所;
        }

        /// <summary>
        /// 短い配列が、長い配列の離れた 2 か所を直に続けているかを調べる
        /// </summary>
        /// <param name="p_短い">短い配列</param>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_場所">長い配列の目印の場所</param>
        /// <returns>継ぎ目の印 (続けていなければ null)</returns>
        private static 継ぎ目の印? Get_継ぎ目(形を決めた配列 p_短い, List<形を決めた配列> p_配列群, Dictionary<ulong, (int A_番号, int A_位置)> p_場所)
        {
            var l_区間群 = Get_区間群(p_短い.A_配列, p_場所);
            foreach (var (l_左, l_右) in l_区間群.Zip(l_区間群.Skip(1)))
            {
                if (l_左.A_長い番号 != l_右.A_長い番号)
                {
                    continue;
                }

                var l_長い = p_配列群[l_左.A_長い番号];
                var l_長さ = l_長い.A_配列.Length;
                var l_Is逆 = l_左.A_Is逆 != l_右.A_Is逆;
                var l_進み = (l_右.A_頭の位置 - l_左.A_末尾の位置) * (l_左.A_Is逆 ? -1 : 1);
                if (l_長さ < C_長さの倍率 * p_短い.A_配列.Length
                    || l_左.A_終わり - l_左.A_始まり + l_右.A_終わり - l_右.A_始まり < C_当たる割合 * p_短い.A_配列.Length
                    || p_短い.A_混入!.A_相対深さ > C_深さの上限 * l_長い.A_混入!.A_相対深さ
                    || (!l_Is逆 && Math.Abs(l_進み - (l_右.A_始まり - l_左.A_終わり + 1)) <= JunctionTipTrimmer.C_近くの上限)
                    || Get_一致の割合(p_短い.A_配列, l_長い.A_配列, l_左, l_右) >= C_続きとみる一致
                    || Get_一致の割合(p_短い.A_配列, l_長い.A_配列, l_右, l_左) >= C_続きとみる一致
                    || !Is内側(l_左.A_末尾の位置)
                    || !Is内側(l_右.A_頭の位置))
                {
                    continue;
                }

                return new 継ぎ目の印(l_左.A_長い番号 + 1, l_左.A_末尾の位置 + 1, l_右.A_頭の位置 + 1, l_Is逆);

                // 端の近くどうしを続けた配列は、環の継ぎ目や末端反復のことがある
                bool Is内側(int p_位置)
                {
                    return p_位置 >= C_片側の最短 && p_位置 < l_長さ - C_片側の最短;
                }
            }

            return null;
        }

        /// <summary>
        /// 片方の区間の並びをそのまま延ばしたときに、もう片方の区間の塩基が長い配列と合う割合
        /// </summary>
        /// <param name="p_短い配列">短い配列</param>
        /// <param name="p_長い配列">長い配列</param>
        /// <param name="p_元">延ばす区間</param>
        /// <param name="p_先">塩基を比べる区間</param>
        /// <returns>合う割合 (長い配列の外へ出る塩基は、合わないと数える)</returns>
        private static double Get_一致の割合(string p_短い配列, string p_長い配列, 区間 p_元, 区間 p_先)
        {
            var l_数 = 0;
            for (var l_番 = p_先.A_始まり; l_番 < p_先.A_終わり; l_番++)
            {
                var l_ずれ = l_番 - p_元.A_始まり;
                var l_位置 = p_元.A_Is逆 ? p_元.A_頭の位置 - l_ずれ : p_元.A_頭の位置 + l_ずれ;
                if (l_位置 >= 0 && l_位置 < p_長い配列.Length && p_短い配列[l_番] == (p_元.A_Is逆 ? Util.V_逆相補(p_長い配列[l_位置].ToString())[0] : p_長い配列[l_位置]))
                {
                    l_数++;
                }
            }

            return (double)l_数 / (p_先.A_終わり - p_先.A_始まり);
        }

        /// <summary>
        /// 短い配列の頭から順に、長い配列の 1 か所に続けて当たる区間を集める (短い区間は除く)
        /// </summary>
        /// <param name="p_配列">短い配列</param>
        /// <param name="p_場所">長い配列の目印の場所</param>
        /// <returns>区間群 (短い配列での始まりの順)</returns>
        private static List<区間> Get_区間群(string p_配列, Dictionary<ulong, (int A_番号, int A_位置)> p_場所)
        {
            var l_逆 = Util.V_逆相補(p_配列);
            List<区間> l_区間群 = [];
            for (var l_位置 = 0; l_位置 + C_目印の長さ <= p_配列.Length; l_位置++)
            {
                if (Get_当たり(l_位置) is not { } l_当たり)
                {
                    continue;
                }

                // 1 塩基の違いを挟んでも、同じ並びの上なら 1 つの区間にまとめる
                if (l_区間群.Count > 0 && l_区間群[^1] is var l_前 && l_前.A_長い番号 == l_当たり.A_長い番号 && l_前.A_Is逆 == l_当たり.A_Is逆 && Math.Abs(Get_ずれ(l_前) - Get_ずれ(l_当たり)) <= C_並びのずれの上限)
                {
                    l_区間群[^1] = l_前 with { A_終わり = l_当たり.A_終わり, A_末尾の位置 = l_当たり.A_末尾の位置 };
                }
                else
                {
                    l_区間群.Add(l_当たり);
                }
            }

            return [.. l_区間群.Where(static x => x.A_終わり - x.A_始まり >= C_片側の最短)];

            区間? Get_当たり(int p_位置)
            {
                if (ReadStartCounter.Get_詰めた値(p_配列, p_位置, C_目印の長さ) is not { } l_順の値 || ReadStartCounter.Get_詰めた値(l_逆, p_配列.Length - p_位置 - C_目印の長さ, C_目印の長さ) is not { } l_逆の値)
                {
                    return null;
                }

                var l_Has順 = p_場所.TryGetValue(l_順の値, out var l_順);
                var l_Has逆 = p_場所.TryGetValue(l_逆の値, out var l_裏);
                if (l_Has順 == l_Has逆 || (l_Has順 ? l_順 : l_裏).A_番号 < 0)
                {
                    return null;
                }

                return l_Has順
                    ? new 区間(l_順.A_番号, false, p_位置, p_位置 + C_目印の長さ, l_順.A_位置, l_順.A_位置 + C_目印の長さ - 1)
                    : new 区間(l_裏.A_番号, true, p_位置, p_位置 + C_目印の長さ, l_裏.A_位置 + C_目印の長さ - 1, l_裏.A_位置);
            }

            // 短い配列と長い配列の位置の差 (逆の向きでは和)。途切れない並びの上では変わらない
            static int Get_ずれ(区間 p_区間)
            {
                return p_区間.A_Is逆 ? p_区間.A_末尾の位置 + p_区間.A_終わり : p_区間.A_末尾の位置 - p_区間.A_終わり;
            }
        }

        #endregion
    }
}
