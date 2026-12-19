namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 1 本の配列の上のリードの始まり
    /// </summary>
    /// <param name="A_順鎖">位置ごとの、順鎖のリードの 5' 端の数</param>
    /// <param name="A_逆鎖">位置ごとの、逆鎖のリードの 5' 端の数</param>
    /// <param name="A_Is錨を置ける">位置ごとの、順鎖の錨が一意に置けるか (深さの分母)</param>
    internal sealed record リードの始まり(long[] A_順鎖, long[] A_逆鎖, bool[] A_Is錨を置ける)
    {
        #region 公開プロパティ

        /// <summary>
        /// 始まりの総数
        /// </summary>
        public long A_総数 => this.A_順鎖.Sum() + this.A_逆鎖.Sum();

        /// <summary>
        /// 錨を置ける位置の数
        /// </summary>
        public int A_置ける位置数 => this.A_Is錨を置ける.Count(static x => x);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 両鎖を合わせた、位置ごとの始まりの数
        /// </summary>
        /// <returns>位置ごとの数</returns>
        public long[] Get_両鎖()
        {
            var l_合計 = new long[this.A_順鎖.Length];
            for (var l_位置 = 0; l_位置 < l_合計.Length; l_位置++)
            {
                l_合計[l_位置] = this.A_順鎖[l_位置] + this.A_逆鎖[l_位置];
            }

            return l_合計;
        }

        #endregion
    }
}
