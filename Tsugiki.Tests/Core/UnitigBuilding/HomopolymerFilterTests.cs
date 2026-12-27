using Tsugiki.Cores.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 1 種類の塩基だけでできた配列の見分けの検証
    /// </summary>
    public class HomopolymerFilterTests
    {
        #region 定数

        /// <summary>
        /// 検証に使う k 長
        /// </summary>
        private const int C_k長 = 7;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 単独の、1 種類の塩基だけの配列を除き、残りの順は変えない
        /// </summary>
        [Fact]
        public void V_単独の1種類だけの配列を除く()
        {
            Assert.Equal([0, 2, 4], HomopolymerFilter.Get_残す番号群(["ACGTTGCAT", "AAAAAAA", "GGATCCATT", "CCCCCCC", "AAAAAAC"], 8));
        }

        /// <summary>
        /// ほかの配列の端と k-1 塩基で重なるものは、逆相補の重なりでも残し、重なりが足りなければ除く
        /// </summary>
        /// <param name="p_相手">ほかの配列</param>
        /// <param name="p_期待">残るか</param>
        [Theory]
        [InlineData("ACGTTAAAAAA", true)]
        [InlineData("AAAAAACGTTG", true)]
        [InlineData("ACGTATTTTTT", true)]
        [InlineData("ACGTTCAAAAA", false)]
        [InlineData("ACGAAAAAATC", false)]
        public void V_端が重なるものは残す(string p_相手, bool p_期待)
        {
            Assert.Equal(p_期待, HomopolymerFilter.Get_残す番号群([p_相手, "AAAAAAA"], C_k長).Contains(1));
        }

        /// <summary>
        /// 1 種類だけの配列しかなければ、何も除かない
        /// </summary>
        [Fact]
        public void V_それしかなければ残す()
        {
            Assert.Equal([0, 1], HomopolymerFilter.Get_残す番号群(["AAAAAAA", "CCCCCCC"], C_k長));
            Assert.Empty(HomopolymerFilter.Get_残す番号群([], C_k長));
        }

        #endregion
    }
}
