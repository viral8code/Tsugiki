namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 泡を読み誤りとみるか、本物の違いとみるか
    /// </summary>
    internal enum 泡の判定
    {
        /// <summary>
        /// 読み誤り (浅い側を消す)
        /// </summary>
        誤り,

        /// <summary>
        /// 本物の違い (準種や少数派の変異)。少数側を消さずに残す
        /// </summary>
        変異,

        /// <summary>
        /// どちらとも決めない (泡のまま残し、印も付けない)
        /// </summary>
        不明,
    }
}
