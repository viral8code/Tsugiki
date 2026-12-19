using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 環に閉じる unitig が、本当に環状のゲノムか、末端反復を持つ線状のゲノムが環に見えているだけかを決める
    /// </summary>
    /// <remarks>
    /// de Bruijn グラフでは、両端に同じ配列 (末端反復) を持つ線状のゲノムも、反復が 1 つに潰れて環に閉じる。
    /// これを環状と書くと、ゲノムの終わりと始まりを繋いだ誤結合になる。
    /// 線状の分子の端では断片の端が必ずそこに来るので、リードの始まり (5' 端) が一点に積み上がる。
    /// 左端では順鎖のリード、右端では逆鎖のリードが積み上がるので、両方を探して次のように決める (PhageTerm と同じ考え方)。
    /// - 積み上がりがない、または片方の鎖だけ: 環状 (片方だけなのは headful 型の環状順列で、環で表すのが普通)
    /// - 順鎖が a、逆鎖が c に積み上がる: a から c までの r 塩基が末端反復。線状のゲノムは a から 1 周と r 塩基
    /// - c が a のすぐ手前: 末端反復なしで a で切れる線状
    /// </remarks>
    internal static class CircularGenomeResolver
    {
        #region 定数

        /// <summary>
        /// 環とみなす周長の下限 (k の倍数)
        /// </summary>
        private const int C_周長の下限の倍率 = 2;

        /// <summary>
        /// リードの始まりを環の上に置くのに使う配列の長さの上限 (1 つの ulong に収まる長さ)
        /// </summary>
        private const int C_錨の長さの上限 = 31;

        /// <summary>
        /// 積み上がりとみなすリードの始まりの数の下限
        /// </summary>
        public const long C_積み上がりの最小数 = 10L;

        /// <summary>
        /// 積み上がりとみなす、1 塩基あたりの平均に対する倍率
        /// </summary>
        public const double C_積み上がりの倍率 = 30D;

        /// <summary>
        /// 積み上がりとみなす、同じ鎖の 2 番目に多い位置に対する倍率 (積み上がりが 1 か所に絞れること)
        /// </summary>
        public const double C_2番目に対する倍率 = 3D;

        /// <summary>
        /// 錨が環の上で一意に決まらないことを表す値
        /// </summary>
        private const long C_一意でない = -1L;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// unitig 群の形を決める
        /// </summary>
        /// <param name="p_unitig群">組み上げた unitig (閉路は 1 周と k-1 塩基の重なりつき)</param>
        /// <param name="p_kmerインデックス">組み上げに使った索引 (環の継ぎ目の分岐を確かめる)</param>
        /// <param name="p_ファイル群">組み上げに使ったリードのファイル</param>
        /// <returns>形を決めた配列 (塩基列の辞書順)</returns>
        public static List<形を決めた配列> Get_形を決めた配列群(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_kmerインデックス, IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            var l_k長 = p_kmerインデックス.A_k長;
            List<形を決めた配列> l_結果 = [];
            List<string> l_環の本体群 = [];
            List<bool> l_継ぎ目に枝 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (Is環に閉じる(l_unitig, l_k長) && Get_継ぎ目の様子(l_unitig, p_kmerインデックス) is { } l_Is枝あり)
                {
                    var l_回転済み = UnitigBuilder.Get_正規回転(l_unitig, l_k長);
                    l_環の本体群.Add(l_回転済み[..(l_回転済み.Length - (l_k長 - 1))]);
                    l_継ぎ目に枝.Add(l_Is枝あり);
                }
                else
                {
                    l_結果.Add(new 形を決めた配列(l_unitig, 配列の形.断片));
                }
            }

            if (l_環の本体群.Count > 0)
            {
                var l_錨の長さ = Math.Min(l_k長, C_錨の長さの上限);
                var (l_順鎖の始まり, l_逆鎖の始まり) = Get_リードの始まり(l_環の本体群, l_錨の長さ, p_ファイル群.Select(static x => x.A_パス));
                for (var l_番号 = 0; l_番号 < l_環の本体群.Count; l_番号++)
                {
                    var l_形 = Get_形を決めた環(l_環の本体群[l_番号], l_順鎖の始まり[l_番号], l_逆鎖の始まり[l_番号]);
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 環 {l_環の本体群[l_番号].Length} bp の積み上がり: 順鎖 {Get_積み上がりの内訳(l_順鎖の始まり[l_番号])}、逆鎖 {Get_積み上がりの内訳(l_逆鎖の始まり[l_番号])}、継ぎ目の枝 {(l_継ぎ目に枝[l_番号] ? "あり" : "なし")}"));
                    l_結果.Add(l_継ぎ目に枝[l_番号] && l_形.A_形 == 配列の形.環状 ? new 形を決めた配列(l_形.A_配列, 配列の形.保留, A_Is継ぎ目に枝: true) : l_形);
                }

                var l_環状の数 = l_結果.Count(static x => x.A_形 == 配列の形.環状);
                if (l_環状の数 > 0)
                {
                    Logger.V_出力(メッセージID.環状と判定, l_環状の数);
                }
            }

            l_結果.Sort(static (x, y) => string.CompareOrdinal(x.A_配列, y.A_配列));
            for (var l_番号 = 0; l_番号 < l_結果.Count; l_番号++)
            {
                switch (l_結果[l_番号].A_形)
                {
                    case 配列の形.末端反復:
                        Logger.V_出力(メッセージID.末端反復と判定, l_番号 + 1, l_結果[l_番号].A_末端反復長);
                        break;
                    case 配列の形.線状:
                        Logger.V_出力(メッセージID.末端で切った, l_番号 + 1);
                        break;
                    case 配列の形.保留:
                        Logger.V_出力(l_結果[l_番号].A_Is継ぎ目に枝 ? メッセージID.継ぎ目に枝があり保留 : メッセージID.環の判定保留, l_番号 + 1);
                        break;
                    default:
                        break;
                }
            }

            return l_結果;
        }

        /// <summary>
        /// unitig が環に閉じるか (末尾の k-1 塩基が先頭の k-1 塩基と同じで、周長が十分ある)
        /// </summary>
        /// <param name="p_unitig">unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>環に閉じるなら真</returns>
        public static bool Is環に閉じる(string p_unitig, int p_k長)
        {
            var l_周長 = p_unitig.Length - (p_k長 - 1);
            return l_周長 >= C_周長の下限の倍率 * p_k長 && p_unitig.AsSpan(0, p_k長 - 1).SequenceEqual(p_unitig.AsSpan(l_周長));
        }

        /// <summary>
        /// 1 周の本体と、両鎖のリードの始まりの数から形を決める
        /// </summary>
        /// <param name="p_本体">環の 1 周 (重なりなし)</param>
        /// <param name="p_順鎖の始まり">位置ごとの、順鎖のリードの 5' 端の数</param>
        /// <param name="p_逆鎖の始まり">位置ごとの、逆鎖のリードの 5' 端の数</param>
        /// <returns>形を決めた配列</returns>
        public static 形を決めた配列 Get_形を決めた環(string p_本体, long[] p_順鎖の始まり, long[] p_逆鎖の始まり)
        {
            var l_周長 = p_本体.Length;
            var l_左端 = Get_積み上がりの位置(p_順鎖の始まり);
            var l_右端 = Get_積み上がりの位置(p_逆鎖の始まり);
            if (l_左端 is not { } l_a || l_右端 is not { } l_c)
            {
                return new 形を決めた配列(p_本体, 配列の形.環状);
            }

            var l_回転済み = string.Concat(p_本体.AsSpan(l_a), p_本体.AsSpan(0, l_a));
            var l_反復長 = (l_c - l_a + 1 + l_周長) % l_周長;
            if (l_反復長 == 0)
            {
                return new 形を決めた配列(l_回転済み, 配列の形.線状);
            }

            return l_反復長 * 2 <= l_周長 ? new 形を決めた配列(l_回転済み + l_回転済み[..l_反復長], 配列の形.末端反復, l_反復長) : new 形を決めた配列(p_本体, 配列の形.保留);
        }

        /// <summary>
        /// リードの始まりが一点に積み上がっている位置を返す
        /// </summary>
        /// <param name="p_始まりの数">位置ごとのリードの 5' 端の数</param>
        /// <returns>積み上がりの位置、なければ null</returns>
        public static int? Get_積み上がりの位置(long[] p_始まりの数)
        {
            if (p_始まりの数.Length == 0)
            {
                return null;
            }

            var l_最大の位置 = 0;
            var l_合計 = 0L;
            for (var l_位置 = 0; l_位置 < p_始まりの数.Length; l_位置++)
            {
                l_合計 += p_始まりの数[l_位置];
                if (p_始まりの数[l_位置] > p_始まりの数[l_最大の位置])
                {
                    l_最大の位置 = l_位置;
                }
            }

            var l_最大 = p_始まりの数[l_最大の位置];
            var l_2番目 = 0L;
            for (var l_位置 = 0; l_位置 < p_始まりの数.Length; l_位置++)
            {
                if (l_位置 != l_最大の位置)
                {
                    l_2番目 = Math.Max(l_2番目, p_始まりの数[l_位置]);
                }
            }

            var l_平均 = (double)l_合計 / p_始まりの数.Length;
            return l_最大 >= C_積み上がりの最小数 && l_最大 >= C_積み上がりの倍率 * l_平均 && l_最大 >= C_2番目に対する倍率 * l_2番目 ? l_最大の位置 : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 環の継ぎ目 (先頭の k-mer へ戻るところ) が分岐しているかを調べる (短い行き止まりの枝は分岐とみなさない)
        /// </summary>
        /// <remarks>
        /// 線状のゲノムの端の近くには、折り返しの断片のように本道と配列の違う短い枝が残ることがあり、枝刈りでは消えない。
        /// 行き止まりの枝は別の場所へ続かないので、形の判定を止める理由にはならない (形を決めるだけで、何も繋がない)。
        /// ただし分子の端の名残かもしれないので、端の積み上がりがないときに環状とは決めない。
        /// 長い枝や合流する枝は反復を通る道かもしれないので、そのときは判定しない。
        /// </remarks>
        /// <param name="p_unitig">環に閉じる unitig</param>
        /// <param name="p_kmerインデックス">組み上げに使った索引</param>
        /// <returns>環の道のほかに道がなければ false、ほかは短い行き止まりだけなら true、それ以外の分岐があれば null</returns>
        private static bool? Get_継ぎ目の様子(string p_unitig, TrustedKmerIndex p_kmerインデックス)
        {
            var l_k長 = p_kmerインデックス.A_k長;
            var l_先頭 = Util.V_変換_塩基列(p_unitig[..l_k長]);
            var l_末尾 = Util.V_変換_塩基列(p_unitig[^l_k長..]);
            var l_候補 = new byte[l_k長];
            var l_Is枝あり = false;
            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                l_候補[0] = l_塩基;
                l_先頭.AsSpan(0, l_k長 - 1).CopyTo(l_候補.AsSpan(1));
                if (p_kmerインデックス.Haskmer(l_候補) && !l_候補.AsSpan().SequenceEqual(l_末尾))
                {
                    if (!TipClipper.Is短い行き止まり(p_kmerインデックス, Util.V_逆相補(l_候補.AsSpan()).ToArray()))
                    {
                        return null;
                    }

                    l_Is枝あり = true;
                }

                l_末尾.AsSpan(1).CopyTo(l_候補);
                l_候補[^1] = l_塩基;
                if (p_kmerインデックス.Haskmer(l_候補) && !l_候補.AsSpan().SequenceEqual(l_先頭))
                {
                    if (!TipClipper.Is短い行き止まり(p_kmerインデックス, l_候補))
                    {
                        return null;
                    }

                    l_Is枝あり = true;
                }
            }

            return l_Is枝あり;
        }

        /// <summary>
        /// 積み上がりの判定に使う数 (最大、平均、2 番目) を書き出し用の文にする (しきい値との余裕を確かめるため)
        /// </summary>
        /// <param name="p_始まりの数">位置ごとのリードの 5' 端の数</param>
        /// <returns>内訳の文</returns>
        private static string Get_積み上がりの内訳(long[] p_始まりの数)
        {
            if (p_始まりの数.Length == 0)
            {
                return "-";
            }

            var l_並べた = p_始まりの数.OrderDescending().ToArray();
            var l_2番目 = l_並べた.Length > 1 ? l_並べた[1] : 0L;
            return FormattableString.Invariant($"最大 {l_並べた[0]} (位置 {Array.IndexOf(p_始まりの数, l_並べた[0])})、平均 {p_始まりの数.Average():F2}、2 番目 {l_2番目}");
        }

        /// <summary>
        /// 錨の長さの塩基を 2 ビットずつ詰めた値にする (A/C/G/T 以外を含めば null)
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <param name="p_開始">開始位置</param>
        /// <param name="p_長さ">錨の長さ</param>
        /// <returns>詰めた値</returns>
        private static ulong? Get_詰めた値(ReadOnlySpan<char> p_配列, int p_開始, int p_長さ)
        {
            var l_値 = 0UL;
            for (var l_位置 = p_開始; l_位置 < p_開始 + p_長さ; l_位置++)
            {
                var l_ID = Util.Get_塩基ID(p_配列[l_位置]);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    return null;
                }

                l_値 = (l_値 << 2) | (uint)(l_ID - 1);
            }

            return l_値;
        }

        /// <summary>
        /// 環の本体群の上に、リードの 5' 端を鎖ごとに数える
        /// </summary>
        /// <param name="p_本体群">環の 1 周 (重なりなし)</param>
        /// <param name="p_錨の長さ">リードの先頭から見る長さ</param>
        /// <param name="p_パス群">リードのファイル</param>
        /// <returns>環ごと・位置ごとの、順鎖と逆鎖のリードの始まりの数</returns>
        private static (long[][] A_順鎖, long[][] A_逆鎖) Get_リードの始まり(IReadOnlyList<string> p_本体群, int p_錨の長さ, IEnumerable<string> p_パス群)
        {
            var l_錨 = new Dictionary<ulong, long>();
            for (var l_番号 = 0; l_番号 < p_本体群.Count; l_番号++)
            {
                var l_本体 = p_本体群[l_番号];
                var l_二周 = l_本体 + l_本体[..Math.Min(l_本体.Length, p_錨の長さ - 1)];
                var l_逆二周 = Util.V_逆相補(l_二周);
                for (var l_位置 = 0; l_位置 < l_本体.Length; l_位置++)
                {
                    V_登録_錨(l_錨, Get_詰めた値(l_二周, l_位置, p_錨の長さ), ((long)l_番号 << 32) | ((long)l_位置 << 1));
                    V_登録_錨(l_錨, Get_詰めた値(l_逆二周, l_二周.Length - p_錨の長さ - l_位置, p_錨の長さ), ((long)l_番号 << 32) | ((long)l_位置 << 1) | 1L);
                }
            }

            var l_順鎖 = p_本体群.Select(static x => new long[x.Length]).ToArray();
            var l_逆鎖 = p_本体群.Select(static x => new long[x.Length]).ToArray();
            foreach (var l_配列 in FastqReader.Get_生リード列([.. p_パス群]))
            {
                if (l_配列.Length < p_錨の長さ || Get_詰めた値(l_配列, 0, p_錨の長さ) is not { } l_値 || !l_錨.TryGetValue(l_値, out var l_置き場所) || l_置き場所 == C_一意でない)
                {
                    continue;
                }

                var l_番号 = (int)(l_置き場所 >> 32);
                var l_位置 = (int)((l_置き場所 & 0xFFFFFFFFL) >> 1);
                if ((l_置き場所 & 1L) == 0L)
                {
                    l_順鎖[l_番号][l_位置]++;
                }
                else
                {
                    var l_周長 = p_本体群[l_番号].Length;
                    l_逆鎖[l_番号][(l_位置 + p_錨の長さ - 1) % l_周長]++;
                }
            }

            return (l_順鎖, l_逆鎖);
        }

        /// <summary>
        /// 錨を登録する (同じ値が別の場所にも出たら一意でないと記す)
        /// </summary>
        /// <param name="p_錨">錨の表</param>
        /// <param name="p_値">詰めた値、A/C/G/T 以外を含めば null</param>
        /// <param name="p_置き場所">環の番号・位置・鎖を詰めた値</param>
        private static void V_登録_錨(Dictionary<ulong, long> p_錨, ulong? p_値, long p_置き場所)
        {
            if (p_値 is not { } l_値)
            {
                return;
            }

            p_錨[l_値] = p_錨.TryGetValue(l_値, out var l_既存) && l_既存 != p_置き場所 ? C_一意でない : p_置き場所;
        }

        #endregion
    }
}
