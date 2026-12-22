namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// リードが対象の配列のどこに当たるか (目印の並びが揃った 1 区間)
    /// </summary>
    /// <param name="A_リード">リードの番号</param>
    /// <param name="A_Is逆">リードの逆相補が当たるか (以下のリードの位置は、当たる向きに直したもの)</param>
    /// <param name="A_リード長">リードの長さ</param>
    /// <param name="A_対象位置群">一致した目印の、対象の上の始まり (昇順)</param>
    /// <param name="A_リード位置群">一致した目印の、リードの上の始まり (昇順)</param>
    /// <param name="A_得点">並びの得点</param>
    internal sealed record ReadMapping(int A_リード, bool A_Is逆, int A_リード長, int[] A_対象位置群, int[] A_リード位置群, double A_得点)
    {
        #region 公開プロパティ

        /// <summary>
        /// 対象の上の当たりの始まり
        /// </summary>
        public int A_対象開始 => this.A_対象位置群[0];

        /// <summary>
        /// 対象の上の当たりの終わり (含まない)
        /// </summary>
        public int A_対象終了 => this.A_対象位置群[^1] + Minimizer.C_k長;

        /// <summary>
        /// リードの上の当たりの始まり
        /// </summary>
        public int A_リード開始 => this.A_リード位置群[0];

        /// <summary>
        /// リードの上の当たりの終わり (含まない)
        /// </summary>
        public int A_リード終了 => this.A_リード位置群[^1] + Minimizer.C_k長;

        #endregion
    }
}
