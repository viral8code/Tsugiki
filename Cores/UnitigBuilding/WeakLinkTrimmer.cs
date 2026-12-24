using Tsugiki.Commons;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 分岐で、隣の道よりずっと浅い短い枝を外す
    /// </summary>
    /// <remarks>
    /// PCR のキメラは、離れた 2 か所を継いだ浅い枝になる。両端とも本道に付くと行き止まりにならないので、枝を刈る処理では外せず、本道が両方の分岐で切れる。
    /// 同じ分岐の最も深い道の C_浅い比 以下しかない枝を外すと、残るのはずっと深い本物の繋がりだけなので、誤った繋がりは生まれない。
    /// 外した k-mer は控えへ移るので、本物の少数派の道なら、後の拾い直しで元のリードを確かめて別の配列に書かれる。
    /// 単純な泡の枝は、少数派の違いとして扱う処理に任せる。
    /// </remarks>
    internal static class WeakLinkTrimmer
    {
        #region 定数

        /// <summary>
        /// 外す枝の長さの上限 (k 長の倍数)
        /// </summary>
        public const int C_長さの倍数 = 3;

        /// <summary>
        /// 外す枝の深さの、同じ分岐の最も深い道に対する比の上限
        /// </summary>
        public const double C_浅い比 = 0.05D;

        /// <summary>
        /// 比べる最も深い道の深さの下限
        /// </summary>
        public const double C_深い道の下限 = 40D;

        /// <summary>
        /// 外して組み直す回数の上限
        /// </summary>
        public const int C_最大の回数 = 5;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 浅い枝を外し、unitig を組み直す
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (外したら組み直したものに変わる)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (外した k-mer はここから消える)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <returns>外した枝の数</returns>
        public static int V_外す(ref List<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計)
        {
            var l_外した数 = 0;
            for (var l_回 = 0; l_回 < C_最大の回数; l_回++)
            {
                var l_外す枝 = Get_外す枝(p_unitig群, p_索引, p_深さ計);
                if (l_外す枝.Count == 0)
                {
                    break;
                }

                foreach (var l_枝 in l_外す枝)
                {
                    TipClipper.V_除去_枝(p_索引, l_枝);
                }

                l_外した数 += l_外す枝.Count;
                p_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            return l_外した数;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 外す枝を選ぶ (索引は変えない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <returns>外す枝</returns>
        internal static List<string> Get_外す枝(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計)
        {
            var l_k長 = p_索引.A_k長;
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, l_k長);
            HashSet<string> l_泡の枝 = new(BubblePopper.Get_泡の候補(p_unitig群, p_索引).SelectMany(static x => new[] { UnitigBuilder.Get_正規向き(x.A_道1), UnitigBuilder.Get_正規向き(x.A_道2), }), StringComparer.Ordinal);

            // 枝の端の k-mer と、同じ分岐から出るほかの道の端の k-mer (分岐の手前に配列がある所だけ)
            List<(string A_枝, string A_端, List<string> A_隣)> l_候補 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > C_長さの倍数 * l_k長 || l_泡の枝.Contains(UnitigBuilder.Get_正規向き(l_unitig)))
                {
                    continue;
                }

                foreach (var l_枝 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    var l_隣 = l_始まり[l_枝[..(l_k長 - 1)]].Where(x => !string.Equals(x, l_枝, StringComparison.Ordinal)).Select(x => x[..l_k長]).ToList();
                    if (l_隣.Count > 0 && TipClipper.Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長).Count > 0)
                    {
                        l_候補.Add((l_unitig, l_枝[..l_k長], l_隣));
                    }
                }
            }

            if (l_候補.Count == 0)
            {
                return [];
            }

            var l_kmer群 = l_候補.SelectMany(static x => x.A_隣.Prepend(x.A_端)).Distinct(StringComparer.Ordinal).ToList();
            var l_深さ = l_kmer群.Zip(p_深さ計.Get_深さ群(l_kmer群)).ToDictionary(static x => x.First, static x => x.Second.A_合計, StringComparer.Ordinal);
            return [.. l_候補.Where(x => x.A_隣.Max(y => l_深さ[y]) is var l_深い && l_深い >= C_深い道の下限 && l_深さ[x.A_端] <= C_浅い比 * l_深い).Select(static x => x.A_枝).Distinct(StringComparer.Ordinal)];
        }

        #endregion
    }
}
