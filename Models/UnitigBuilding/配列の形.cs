namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 書き出す配列の形
    /// </summary>
    internal enum 配列の形
    {
        /// <summary>
        /// 環に閉じない断片 (形は分からない)
        /// </summary>
        断片,

        /// <summary>
        /// 環に閉じ、決まった端にリードの始まりが積み上がらない (環状、または環状順列)
        /// </summary>
        環状,

        /// <summary>
        /// 環に閉じるが、リードの始まりが区間の両端に積み上がる (末端反復を持つ線状ゲノム)
        /// </summary>
        末端反復,

        /// <summary>
        /// 環に閉じるが、リードの始まりが一点の両側から積み上がる (そこで切れる線状ゲノム)
        /// </summary>
        線状,

        /// <summary>
        /// 環に閉じるが、積み上がりの形が末端反復に合わず判定を保留した
        /// </summary>
        保留,
    }
}
