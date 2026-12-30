using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 信頼できる k-mer 集合から、分岐のない unitig をすべて組み上げる (分岐のない閉路も含む)
    /// </summary>
    internal static class UnitigBuilder
    {
        #region 公開メソッド

        /// <summary>
        /// 信頼できる k-mer 集合から unitig を組み上げ、向きと回転をそろえて序数順に並べて返す
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <returns>unitig の配列 (向きと回転をそろえ、重複なし、序数順)</returns>
        public static List<string> Get_unitig群(TrustedKmerIndex p_kmerインデックス)
        {
            return (p_kmerインデックス.A_前回 is { } l_前回 ? Get_一部を作り直したunitig群(p_kmerインデックス, l_前回) : null) ?? Get_全部作り直したunitig群(p_kmerインデックス);
        }

        /// <summary>
        /// 信頼できる k-mer をすべて調べて unitig 群を作る
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <returns>unitig 群 (文字の順)</returns>
        internal static List<string> Get_全部作り直したunitig群(TrustedKmerIndex p_kmerインデックス)
        {
            var (l_正規形, l_環群, l_Has残り) = Get_辿ったunitig群(p_kmerインデックス, p_kmerインデックス.Get_開始kmer一覧(), null);
            List<string> l_結果 = [.. l_正規形.Order(StringComparer.Ordinal)];
            V_覚える(p_kmerインデックス, l_結果, l_環群, l_Has残り);
            return l_結果;
        }

        /// <summary>
        /// 配列とその逆相補のうち、序数比較で小さいほうを返す (起点の並びに左右されない向きにそろえる)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>正規の向きの配列</returns>
        public static string Get_正規向き(string p_配列)
        {
            var l_逆相補 = Util.V_逆相補(p_配列);
            return string.CompareOrdinal(p_配列, l_逆相補) <= 0 ? p_配列 : l_逆相補;
        }

        /// <summary>
        /// 閉路の unitig を、両方の向きのうち序数比較で最小の k-mer から始まる回転にそろえる (起点の k-mer に左右されないようにする)
        /// </summary>
        /// <param name="p_配列">閉路を 1 周した配列 (末尾の k-1 塩基は先頭と同じ)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>正規の回転と向きの配列</returns>
        public static string Get_正規回転(string p_配列, int p_k長)
        {
            var l_周長 = p_配列.Length - (p_k長 - 1);
            if (l_周長 <= 0)
            {
                return Get_正規向き(p_配列);
            }

            string? l_最良 = null;
            foreach (var l_向き in new[] { p_配列, Util.V_逆相補(p_配列), })
            {
                var l_本体 = l_向き[..l_周長];
                var l_二周 = string.Concat(Enumerable.Repeat(l_本体, 2 + ((p_k長 + l_周長 - 1) / l_周長)));
                var l_開始 = 0;
                for (var l_位置 = 1; l_位置 < l_周長; l_位置++)
                {
                    if (l_二周.AsSpan(l_位置, p_k長).SequenceCompareTo(l_二周.AsSpan(l_開始, p_k長)) < 0)
                    {
                        l_開始 = l_位置;
                    }
                }

                var l_候補 = l_二周.Substring(l_開始, l_周長 + p_k長 - 1);
                if (l_最良 is null || string.CompareOrdinal(l_候補, l_最良) < 0)
                {
                    l_最良 = l_候補;
                }
            }

            return l_最良!;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 前に作ってから変わった k-mer に触れる unitig だけを作り直す
        /// </summary>
        /// <remarks>
        /// unitig の始まりと終わりは、その k-mer の隣と、隣の反対側の隣の有無だけで決まる。
        /// 変わった k-mer の 2 つ隣までを 1 つも含まない unitig は、すべて作り直しても同じになるので、そのまま使う。
        /// </remarks>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_前回">前に作った unitig 群と、その後に変わった k-mer</param>
        /// <returns>unitig 群 (文字の順)。閉路にもならない覆い残しが出たら null (すべて作り直す)</returns>
        private static List<string>? Get_一部を作り直したunitig群(TrustedKmerIndex p_kmerインデックス, 前回のunitig群 p_前回)
        {
            if (p_前回.A_変わったkmer.Count == 0)
            {
                return [.. p_前回.A_並び];
            }

            var l_k長 = p_kmerインデックス.A_k長;
            var l_近く = Get_近くのkmer(p_前回.A_変わったkmer, l_k長);
            var l_Is触れる = new bool[p_前回.A_並び.Count];
            _ = Parallel.For(0, l_Is触れる.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i => l_Is触れる[i] = Get_正規形群(p_前回.A_並び[i], l_k長).Any(l_近く.Contains));

            // 作り直すのは、触れた unitig の k-mer と、変わった所の近くの k-mer (どの unitig にも入っていなかったものを含む)
            HashSet<UInt128> l_調べる群 = new(KmerComparer.S_共通);
            l_調べる群.UnionWith(l_近く.Where(x => p_kmerインデックス.Haskmer_正規形(0, x)));
            List<string> l_残す群 = [];
            for (var l_番 = 0; l_番 < l_Is触れる.Length; l_番++)
            {
                if (l_Is触れる[l_番])
                {
                    l_調べる群.UnionWith(Get_正規形群(p_前回.A_並び[l_番], l_k長).Where(x => p_kmerインデックス.Haskmer_正規形(0, x)));
                }
                else
                {
                    l_残す群.Add(p_前回.A_並び[l_番]);
                }
            }

            var (l_正規形, l_環群, l_Has残り) = Get_辿ったunitig群(p_kmerインデックス, p_kmerインデックス.Get_開始kmer一覧(l_調べる群), l_調べる群);
            if (l_Has残り)
            {
                return null;
            }

            l_環群.UnionWith(l_残す群.Where(p_前回.A_環群.Contains));
            var l_結果 = Get_まとめた並び(l_残す群, [.. l_正規形.Order(StringComparer.Ordinal)]);
            V_覚える(p_kmerインデックス, l_結果, l_環群, p_Has残り: false);
            return l_結果;
        }

        /// <summary>
        /// 開始点から辿った unitig と、それが覆わなかった閉路を集める
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_開始kmer">開始点</param>
        /// <param name="p_調べる群">閉路を探す k-mer の正規形 (null ならすべての信頼できる k-mer)</param>
        /// <returns>正規の向きにした unitig 群、そのうち閉路から作ったもの、閉路にもならない覆い残しがあるか</returns>
        private static (HashSet<string> A_正規形, HashSet<string> A_環群, bool A_Has残り) Get_辿ったunitig群(TrustedKmerIndex p_kmerインデックス, List<byte[]> p_開始kmer, IReadOnlyCollection<UInt128>? p_調べる群)
        {
            var l_k長 = p_kmerインデックス.A_k長;
            var l_walk結果 = UnitigMaker.Get_walk結果(p_kmerインデックス, p_開始kmer);
            HashSet<string> l_正規形 = [.. l_walk結果.AsParallel().AsOrdered().WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)).Select(Get_正規向き)];
            var l_閉路の開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(p_kmerインデックス, [.. l_正規形], l_k長, out var l_Has残り, p_調べる群);
            HashSet<string> l_環群 = new(StringComparer.Ordinal);
            if (l_閉路の開始kmer.Count > 0)
            {
                l_環群.UnionWith(UnitigMaker.Get_walk結果(p_kmerインデックス, l_閉路の開始kmer).Select(x => Get_正規回転(x, l_k長)));
                l_正規形.UnionWith(l_環群);
            }

            return (l_正規形, l_環群, l_Has残り);
        }

        /// <summary>
        /// 作った unitig 群を索引に覚えさせる (閉路にもならない覆い残しがあれば、次もすべて作り直すので覚えない)
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_unitig群">作った unitig 群 (文字の順)</param>
        /// <param name="p_環群">そのうち、閉路から作ったもの</param>
        /// <param name="p_Has残り">閉路にもならない覆い残しがあるか</param>
        private static void V_覚える(TrustedKmerIndex p_kmerインデックス, List<string> p_unitig群, HashSet<string> p_環群, bool p_Has残り)
        {
            if (p_環群.Count > 0)
            {
                Logger.V_出力(メッセージID.分岐のない閉路, p_環群.Count);
            }

            if (p_Has残り)
            {
                p_kmerインデックス.V_忘れる_unitig群();
            }
            else
            {
                // 渡した先が並びを変えても影響しないように、写しを覚える
                p_kmerインデックス.V_覚える_unitig群([.. p_unitig群], p_環群);
            }
        }

        /// <summary>
        /// k-mer と、その 2 つ隣までの k-mer (索引にあるかは問わない)
        /// </summary>
        /// <param name="p_正規形群">k-mer の正規形</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>正規形の集合</returns>
        private static HashSet<UInt128> Get_近くのkmer(IReadOnlyCollection<UInt128> p_正規形群, int p_k長)
        {
            HashSet<UInt128> l_結果 = new(p_正規形群, KmerComparer.S_共通);
            foreach (var l_正規形 in p_正規形群)
            {
                foreach (var l_隣 in Get_隣(new 両向きのkmer(l_正規形, TrustedKmerIndex.Get_逆相補_中(l_正規形, p_k長)), p_k長))
                {
                    _ = l_結果.Add(l_隣.A_正規);
                    foreach (var l_隣の隣 in Get_隣(l_隣, p_k長))
                    {
                        _ = l_結果.Add(l_隣の隣.A_正規);
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 前後に 1 塩基ずらした 8 通りの k-mer
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>隣の k-mer</returns>
        private static IEnumerable<両向きのkmer> Get_隣(両向きのkmer p_kmer, int p_k長)
        {
            for (var l_塩基 = 0; l_塩基 < 4; l_塩基++)
            {
                yield return p_kmer.Get_次(l_塩基, p_k長);
                yield return p_kmer.Get_前(l_塩基, p_k長);
            }
        }

        /// <summary>
        /// 配列の k-mer の正規形を順に返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>正規形</returns>
        private static IEnumerable<UInt128> Get_正規形群(string p_配列, int p_k長)
        {
            両向きのkmer l_値 = default;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                l_値 = l_値.Get_次(Util.Get_塩基ID(p_配列[l_位置]) - Consts.塩基ID.A, p_k長);
                if (l_位置 >= p_k長 - 1)
                {
                    yield return l_値.A_正規;
                }
            }
        }

        /// <summary>
        /// 文字の順に並んだ 2 つの群を、順を保ってまとめる (同じ配列は 1 つにする)
        /// </summary>
        /// <param name="p_群1">群</param>
        /// <param name="p_群2">もう 1 つの群</param>
        /// <returns>まとめた群</returns>
        private static List<string> Get_まとめた並び(List<string> p_群1, List<string> p_群2)
        {
            List<string> l_結果 = new(p_群1.Count + p_群2.Count);
            var (l_番1, l_番2) = (0, 0);
            while (l_番1 < p_群1.Count || l_番2 < p_群2.Count)
            {
                var l_比較 = l_番1 >= p_群1.Count ? 1 : l_番2 >= p_群2.Count ? -1 : string.CompareOrdinal(p_群1[l_番1], p_群2[l_番2]);
                l_結果.Add(l_比較 <= 0 ? p_群1[l_番1] : p_群2[l_番2]);
                l_番1 += l_比較 <= 0 ? 1 : 0;
                l_番2 += l_比較 >= 0 ? 1 : 0;
            }

            return l_結果;
        }

        #endregion
    }
}
