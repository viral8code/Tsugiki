using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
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
            var l_k長 = p_kmerインデックス.A_k長;
            var l_walk結果 = UnitigMaker.Get_walk結果(p_kmerインデックス, p_kmerインデックス.Get_開始kmer一覧());
            HashSet<string> l_正規形 = [.. l_walk結果.AsParallel().AsOrdered().WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)).Select(Get_正規向き)];
            var l_閉路の開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(p_kmerインデックス, [.. l_正規形], l_k長);
            if (l_閉路の開始kmer.Count > 0)
            {
                Logger.V_出力(メッセージID.分岐のない閉路, l_閉路の開始kmer.Count);
                l_正規形.UnionWith(UnitigMaker.Get_walk結果(p_kmerインデックス, l_閉路の開始kmer).Select(x => Get_正規回転(x, l_k長)));
            }

            return [.. l_正規形.Order(StringComparer.Ordinal)];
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
    }
}
