namespace Tsugiki.Models.Foundation
{
    /// <summary>
    /// 本物の違い (準種や少数派の変異) とみた泡の書き方
    /// </summary>
    internal enum 変異の書き方
    {
        /// <summary>
        /// 多数側を通しで 1 本にし、少数側をそれを指す別の配列に書く (条件を外れる泡は切ったまま)
        /// </summary>
        通す = 0,

        /// <summary>
        /// どの泡も違いの所で切ったまま、両方の枝に印を付ける
        /// </summary>
        切る = 1,
    }
}
