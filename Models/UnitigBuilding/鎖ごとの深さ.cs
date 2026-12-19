namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 配列の深さ (k-mer の出現回数の中央値) を、両鎖の合計と鎖ごとに持つ
    /// </summary>
    /// <param name="A_合計">両鎖の合計</param>
    /// <param name="A_順鎖">配列と同じ向きに読んだリードだけ (分からなければ null)</param>
    /// <param name="A_逆鎖">配列と逆の向きに読んだリードだけ (分からなければ null)</param>
    internal sealed record 鎖ごとの深さ(double A_合計, double? A_順鎖, double? A_逆鎖)
    {
        #region 定数

        /// <summary>
        /// 片方の鎖で欠けているとみなす深さの比の上限
        /// </summary>
        public const double C_片鎖の比 = 0.1D;

        /// <summary>
        /// 片方の鎖で欠けているとみなすのに、比べる側がその鎖で読まれているべき深さ
        /// </summary>
        public const double C_片鎖の最小深さ = 10D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// この深さ (浅い側) が、比べる深さ (深い側) に対して、どちらかの鎖でほとんど読まれていないか
        /// </summary>
        /// <remarks>
        /// 片方の鎖のリードにだけ出る違いは、決まった場所で起きる読み誤りとみなせる。
        /// 比べる側がその鎖で C_片鎖の最小深さ 以上読まれていて、こちらがその C_片鎖の比 倍以下なら真。
        /// 鎖ごとの値が分からなければ偽。
        /// </remarks>
        /// <param name="p_比べる">比べる深さ (深い側)</param>
        /// <returns>片方の鎖だけに偏っていれば真</returns>
        public bool Is片鎖に偏る(鎖ごとの深さ p_比べる)
        {
            return Is鎖で欠ける(this.A_順鎖, p_比べる.A_順鎖) || Is鎖で欠ける(this.A_逆鎖, p_比べる.A_逆鎖);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ある鎖で、こちらが比べる側に対してほとんど読まれていないか
        /// </summary>
        /// <param name="p_こちら">こちらの、その鎖の深さ</param>
        /// <param name="p_比べる">比べる側の、その鎖の深さ</param>
        /// <returns>欠けていれば真</returns>
        private static bool Is鎖で欠ける(double? p_こちら, double? p_比べる)
        {
            return p_こちら is { } l_こちら && p_比べる is { } l_比べる && l_比べる >= C_片鎖の最小深さ && l_こちら <= C_片鎖の比 * l_比べる;
        }

        #endregion
    }
}
