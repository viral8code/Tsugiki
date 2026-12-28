namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 見つけた継ぎ目に共通の配列 (プライマーの尾やバーコードなど) を目印に、端どうしがくっついたリードを切り分ける
    /// </summary>
    /// <remarks>
    /// 組み上げた配列を継ぎ目で切るだけでは、くっついたままのリードが磨きや次の種に使われて、また繋がる。
    /// どの分節の端にも同じ配列が付いているので、多くの継ぎ目に出る k-mer が、リードの中の継ぎ目の印になる。
    /// </remarks>
    internal static class ChimericReadSplitter
    {
        #region 定数

        /// <summary>
        /// 共通の配列を決めるのに要る継ぎ目の数 (少ないと、分節に固有の配列まで共通に見える)
        /// </summary>
        private const int C_継ぎ目の数の下限 = 10;

        /// <summary>
        /// 共通とみなす、k-mer が出る継ぎ目の割合の下限
        /// </summary>
        private const double C_共通の割合 = 0.3D;

        /// <summary>
        /// 1 つの継ぎ目として扱う、共通の k-mer の間の上限 (間にバーコードが挟まる)
        /// </summary>
        private const int C_間の上限 = 40;

        /// <summary>
        /// リードの端の側とみなす長さ (端に付いた共通の配列は継ぎ目ではないので切らない)
        /// </summary>
        private const int C_端の長さ = 100;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 多くの継ぎ目に出る k-mer
        /// </summary>
        /// <param name="p_継ぎ目群">継ぎ目の前後の配列</param>
        /// <returns>両向きをまとめた k-mer、継ぎ目が少ないか共通の配列がなければ空</returns>
        public static HashSet<uint> Get_共通のkmer群(IReadOnlyCollection<byte[]> p_継ぎ目群)
        {
            return p_継ぎ目群.Count < C_継ぎ目の数の下限
                ? []
                : [.. p_継ぎ目群.SelectMany(static x => ConcatemerFilter.Get_kmer群(x).Distinct()).CountBy(static x => x)
                    .Where(x => x.Value >= C_共通の割合 * p_継ぎ目群.Count).Select(static x => x.Key)];
        }

        /// <summary>
        /// リードの中の共通の配列の真ん中で切る
        /// </summary>
        /// <param name="p_リード">符号の列</param>
        /// <param name="p_共通">共通の k-mer</param>
        /// <returns>切り分けたリード (切る所がなければ元のまま 1 本)</returns>
        public static List<byte[]> Get_切り分けたリード(byte[] p_リード, HashSet<uint> p_共通)
        {
            var l_値群 = ConcatemerFilter.Get_kmer群(p_リード);
            List<byte[]> l_結果 = [];
            var (l_左, l_始まり, l_終わり) = (0, -1, -1);
            for (var l_位置 = 0; l_位置 <= l_値群.Length; l_位置++)
            {
                var l_Is終端 = l_位置 == l_値群.Length;
                if (l_始まり >= 0 && (l_Is終端 || l_位置 - l_終わり > C_間の上限))
                {
                    if (l_始まり >= C_端の長さ && l_終わり <= p_リード.Length - C_端の長さ)
                    {
                        var l_中 = (l_始まり + l_終わり) / 2;
                        l_結果.Add(p_リード[l_左..l_中]);
                        l_左 = l_中;
                    }

                    l_始まり = -1;
                }

                if (!l_Is終端 && p_共通.Contains(l_値群[l_位置]))
                {
                    l_始まり = l_始まり < 0 ? l_位置 : l_始まり;
                    l_終わり = l_位置 + ConcatemerFilter.C_k長;
                }
            }

            l_結果.Add(l_左 == 0 ? p_リード : p_リード[l_左..]);
            return l_結果;
        }

        #endregion
    }
}
