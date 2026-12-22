namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// リードを対象の配列に塩基の単位で並べた結果
    /// </summary>
    /// <param name="A_対象開始">並びが始まる対象の位置</param>
    /// <param name="A_位置群">対象の列ごとの、リードの位置 (その列の塩基の始まり。長さは列の数 + 1 で、最後は並びの終わり)。
    /// 列 i に並ぶリードの塩基は [位置群[i], 位置群[i + 1]) で、欠失なら空、挿入があれば 2 塩基以上になる</param>
    internal sealed record BaseAlignment(int A_対象開始, int[] A_位置群)
    {
        #region 公開プロパティ

        /// <summary>
        /// 並びが終わる対象の位置 (含まない)
        /// </summary>
        public int A_対象終了 => this.A_対象開始 + this.A_位置群.Length - 1;

        #endregion
    }
}
