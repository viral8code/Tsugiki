namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 繋いだ所をリード対で点検した判定
    /// </summary>
    internal enum 点検の判定
    {
        /// <summary>
        /// またぐ対が少なすぎるか、比べる所が足りず、判定できない
        /// </summary>
        見えない,

        /// <summary>
        /// またぐ対の数も距離も、見込みと合う
        /// </summary>
        合う,

        /// <summary>
        /// 見込まれるはずの、またぐ対がない (別の所へ繋いだ疑い)
        /// </summary>
        対がない,

        /// <summary>
        /// またぐ対の距離が見込みと合わない (間の長さを誤った疑い)
        /// </summary>
        距離が合わない,
    }
}
