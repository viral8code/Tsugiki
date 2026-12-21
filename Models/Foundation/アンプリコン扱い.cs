namespace Tsugiki.Models.Foundation
{
    /// <summary>
    /// タイル状のアンプリコンのデータとして扱うかどうか
    /// </summary>
    internal enum アンプリコン扱い
    {
        /// <summary>
        /// リードの先頭がプライマーの位置に積み上がる (アンプリコンを丸ごと読んだ) データだけ扱う
        /// </summary>
        自動 = 0,

        /// <summary>
        /// 積み上がりによらず扱う (アンプリコンを断片化して読んだデータなど)
        /// </summary>
        常に = 1,

        /// <summary>
        /// 扱わない
        /// </summary>
        しない = 2,
    }
}
