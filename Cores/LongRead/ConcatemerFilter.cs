using Tsugiki.Commons;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 短い配列が何十回も連なったリード (プライマーの連結など) が大半を占めるとき、連なりを除いて間の配列だけを残す
    /// </summary>
    /// <remarks>
    /// 増幅の条件によっては、プライマーどうしが繋がって伸びた作り物がリードの大半になる。どのリードも同じ配列を持つので、
    /// 種にすると全部のリードが当たり、違う配列を作り続けて終わらない。
    /// 本物の断片が連なりの間に挟まったリードもあるので、多くのリードで連なっている配列の所で切り、残りを使う。
    /// ウイルスにも縦の繰り返しはあり、そこを読んだリードは同じ形に見えるので、大半を占めないときは何も除かない。
    /// </remarks>
    internal static class ConcatemerFilter
    {
        #region 定数

        /// <summary>
        /// 繰り返しを数える k-mer の長さ
        /// </summary>
        internal const int C_k長 = 13;

        /// <summary>
        /// 繰り返しとみなす、リードの中での出現回数の下限
        /// </summary>
        private const int C_出現回数の下限 = 3;

        /// <summary>
        /// 連なりとみなす、繰り返しの k-mer の割合の下限 (これを超えるもの)
        /// </summary>
        private const double C_繰り返しの割合 = 0.2D;

        /// <summary>
        /// 除くのに要る、連なりのリードの割合の下限 (これを超えるとき)
        /// </summary>
        private const double C_連なりのリードの割合 = 0.5D;

        /// <summary>
        /// 連なる配列の一部とみなす k-mer が、繰り返し出るリードの割合の下限 (連なりのリードに対する)
        /// </summary>
        private const double C_共通の割合 = 0.1D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 連なりのリードが半分を超えるなら、連なる配列の所で切り、残りの長いものを返す
        /// </summary>
        /// <param name="p_リード群">リードの符号の列</param>
        /// <param name="p_長さの下限">切った後に残す長さの下限</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>残した配列 (元の並び順)。連なりが半分以下なら元のまま</returns>
        public static List<byte[]> Get_連なりを除いたリード群(List<byte[]> p_リード群, int p_長さの下限, int p_スレッド数)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            var l_連なり = new bool[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, l_並列, x => l_連なり[x] = Get_繰り返しの割合(p_リード群[x]) > C_繰り返しの割合);
            var l_数 = l_連なり.Count(static x => x);
            if (l_数 <= C_連なりのリードの割合 * p_リード群.Count)
            {
                return p_リード群;
            }

            // 多くのリードで繰り返し出る k-mer が、連なっている配列
            Dictionary<uint, int> l_リード数 = [];
            foreach (var l_リード in p_リード群.Where((_, x) => l_連なり[x]))
            {
                foreach (var l_値 in Get_繰り返しのkmer群(Get_kmer群(l_リード)))
                {
                    l_リード数[l_値] = l_リード数.GetValueOrDefault(l_値) + 1;
                }
            }

            var l_共通 = l_リード数.Where(x => x.Value >= C_共通の割合 * l_数).Select(static x => x.Key).ToHashSet();
            var l_片群 = new List<byte[]>[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, l_並列, x => l_片群[x] = Get_間の配列群(p_リード群[x], l_共通, p_長さの下限));
            List<byte[]> l_結果 = [.. l_片群.SelectMany(static x => x)];
            var l_文 = FormattableString.Invariant($"[Warning] 短い配列が何度も連なったリードが {p_リード群.Count:N0} 本のうち {l_数:N0} 本ある。プライマーなどの連結とみて除き、間の {p_長さの下限} bp 以上の配列 {l_結果.Count:N0} 本を使う");
            Logger.V_出力_そのまま(l_文);
            Logger.V_出力_画面だけ(l_文);
            return l_結果;
        }

        /// <summary>
        /// リードの k-mer のうち、同じリードの中に何度も出るものの割合 (向きは区別しない)
        /// </summary>
        /// <param name="p_リード">符号の列</param>
        /// <returns>割合</returns>
        public static double Get_繰り返しの割合(ReadOnlySpan<byte> p_リード)
        {
            var l_値群 = Get_kmer群(p_リード);
            var l_繰り返し = Get_繰り返しのkmer群(l_値群).ToHashSet();
            return l_値群.Length == 0 ? 0D : (double)l_値群.Count(l_繰り返し.Contains) / l_値群.Length;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 位置の順の k-mer (両向きの小さい方)
        /// </summary>
        /// <param name="p_リード">符号の列</param>
        /// <returns>k-mer の値</returns>
        internal static uint[] Get_kmer群(ReadOnlySpan<byte> p_リード)
        {
            const uint C_マスク = (1U << (2 * C_k長)) - 1U;
            var l_値群 = new uint[Math.Max(0, p_リード.Length - C_k長 + 1)];
            var (l_順, l_逆) = (0U, 0U);
            for (var l_位置 = 0; l_位置 < p_リード.Length; l_位置++)
            {
                l_順 = ((l_順 << 2) | p_リード[l_位置]) & C_マスク;
                l_逆 = (l_逆 >> 2) | ((3U - p_リード[l_位置]) << (2 * (C_k長 - 1)));
                if (l_位置 >= C_k長 - 1)
                {
                    l_値群[l_位置 - C_k長 + 1] = Math.Min(l_順, l_逆);
                }
            }

            return l_値群;
        }

        /// <summary>
        /// 何度も出る k-mer
        /// </summary>
        /// <param name="p_値群">k-mer の値</param>
        /// <returns>重なりのない値</returns>
        private static List<uint> Get_繰り返しのkmer群(uint[] p_値群)
        {
            var l_並べた = p_値群.ToArray();
            Array.Sort(l_並べた);
            List<uint> l_結果 = [];
            for (var l_番 = C_出現回数の下限 - 1; l_番 < l_並べた.Length; l_番++)
            {
                if (l_並べた[l_番] == l_並べた[l_番 - C_出現回数の下限 + 1] && (l_結果.Count == 0 || l_結果[^1] != l_並べた[l_番]))
                {
                    l_結果.Add(l_並べた[l_番]);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 連なる配列の k-mer に覆われない、長い区間
        /// </summary>
        /// <param name="p_リード">符号の列</param>
        /// <param name="p_共通">連なる配列の k-mer</param>
        /// <param name="p_長さの下限">返す長さの下限</param>
        /// <returns>区間の配列</returns>
        private static List<byte[]> Get_間の配列群(byte[] p_リード, HashSet<uint> p_共通, int p_長さの下限)
        {
            var l_値群 = Get_kmer群(p_リード);
            List<byte[]> l_結果 = [];
            var l_から = 0;
            for (var l_位置 = 0; l_位置 <= l_値群.Length; l_位置++)
            {
                var l_Is終わり = l_位置 == l_値群.Length;
                if (!l_Is終わり && !p_共通.Contains(l_値群[l_位置]))
                {
                    continue;
                }

                var l_まで = l_Is終わり ? p_リード.Length : l_位置;
                if (l_まで - l_から >= p_長さの下限)
                {
                    l_結果.Add(p_リード[l_から..l_まで]);
                }

                l_から = l_位置 + C_k長;
            }

            return l_結果;
        }

        #endregion
    }
}
