using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 株が何本も混ざり、違いが k より近くに並んで、グラフが短い配列の絡みになっているかを決める
    /// </summary>
    /// <remarks>
    /// 株の違いが k より近くに並ぶと、バブルが重なって絡みになり、リードがどれだけ深くても細切れになる。k を上げれば、違いどうしが離れて見える。
    /// 本体の塊 (深さと塩基の積の合計が最も大きい成分) だけで見る。宿主や混入の断片は別の成分になり、絡んでいても数えない。
    /// </remarks>
    internal static class TangleDetector
    {
        #region 定数

        /// <summary>
        /// 絡みの配列とみる長さの上限 (塩基)
        /// </summary>
        public const int C_短い配列の上限 = 200;

        /// <summary>
        /// 本体の塊の塩基のうち、両端が分かれ道に接する短い配列がこの割合以上なら、絡んでいるとみる
        /// </summary>
        public const double C_絡みの割合の下限 = 0.1D;

        /// <summary>
        /// 最長の配列が本体の塊の塩基のこの割合を超えれば、絡みがあっても細切れとはみない
        /// </summary>
        public const double C_最長の割合の上限 = 0.25D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 本体の塊の、絡みの割合と最長の配列の割合を求める
        /// </summary>
        /// <param name="p_配列群">形と混入の印を決めた配列 (少数側を足す前のもの)</param>
        /// <param name="p_k長">組み上げの k 長</param>
        /// <returns>本体の塊の塩基のうち、両端が分かれ道に接する短い配列の割合と、最長の配列の割合 (塊がなければどちらも 0)</returns>
        public static (double A_絡みの割合, double A_最長の割合) Get_割合(IReadOnlyList<形を決めた配列> p_配列群, int p_k長)
        {
            var l_本体の塊 = p_配列群.Where(static x => x.A_混入 is not null).GroupBy(static x => x.A_混入!.A_成分番号).MaxBy(x => x.Sum(y => (y.A_混入!.A_相対深さ ?? 0D) * Get_k_mer数(y, p_k長)))?.ToList() ?? [];
            var l_合計 = l_本体の塊.Sum(x => (long)Get_k_mer数(x, p_k長));
            if (l_合計 == 0L)
            {
                return (0D, 0D);
            }

            // 端の k-1 塩基をほかの配列の端と分け合っていれば、その端は分かれ道に接する
            var l_端の数 = l_本体の塊.Where(x => x.A_配列.Length >= p_k長).SelectMany(x => new[] { Get_頭(x, p_k長), Get_尾(x, p_k長), }.Distinct(StringComparer.Ordinal)).CountBy(static x => x, StringComparer.Ordinal).ToDictionary(StringComparer.Ordinal);
            var l_絡み = l_本体の塊.Where(x => x.A_配列.Length >= p_k長 && x.A_配列.Length < C_短い配列の上限 && l_端の数[Get_頭(x, p_k長)] > 1 && l_端の数[Get_尾(x, p_k長)] > 1).Sum(x => (long)Get_k_mer数(x, p_k長));
            return ((double)l_絡み / l_合計, (double)l_本体の塊.Max(x => Get_k_mer数(x, p_k長)) / l_合計);
        }

        /// <summary>
        /// 株が何本も混ざって絡み、細切れになっているか
        /// </summary>
        /// <param name="p_絡みの割合">本体の塊の、絡みの割合</param>
        /// <param name="p_最長の割合">本体の塊の、最長の配列の割合</param>
        /// <returns>細切れなら真</returns>
        public static bool Is細切れ(double p_絡みの割合, double p_最長の割合)
        {
            return p_絡みの割合 >= C_絡みの割合の下限 && p_最長の割合 <= C_最長の割合の上限;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の k-mer の数 (隣の配列と重なる k-1 塩基を数えない長さ)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>k-mer の数</returns>
        private static int Get_k_mer数(形を決めた配列 p_配列, int p_k長)
        {
            return Math.Max(0, p_配列.A_配列.Length - p_k長 + 1);
        }

        /// <summary>
        /// 頭の k-1 塩基 (正規向き)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>頭</returns>
        private static string Get_頭(形を決めた配列 p_配列, int p_k長)
        {
            return UnitigBuilder.Get_正規向き(p_配列.A_配列[..(p_k長 - 1)]);
        }

        /// <summary>
        /// 尾の k-1 塩基 (正規向き)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>尾</returns>
        private static string Get_尾(形を決めた配列 p_配列, int p_k長)
        {
            return UnitigBuilder.Get_正規向き(p_配列.A_配列[^(p_k長 - 1)..]);
        }

        #endregion
    }
}
