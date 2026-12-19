using Tsugiki.IO;

namespace Tsugiki.Tests.IO
{
    /// <summary>
    /// AdapterSniffer (アダプターの読み抜けの割合) のテスト
    /// </summary>
    public class AdapterSnifferTests
    {
        #region 公開メソッド

        /// <summary>
        /// Nextera のアダプターを含むリードの割合を数える
        /// </summary>
        [Fact]
        public void Nexteraの読み抜けの割合を数える()
        {
            var l_リード群 = new[] { "ACGTACGTACGTCTGTCTCTTATACACATCTCCGAG", "ACGTACGTACGTACGTACGT", "TTTTCTGTCTCTTATACACATCTAAAA", "GGGGGGGGGGGGG", };
            var (l_名前, l_割合) = AdapterSniffer.Get_読み抜けの割合(l_リード群);
            Assert.Equal("Nextera", l_名前);
            Assert.Equal(0.5D, l_割合);
        }

        /// <summary>
        /// アダプターがなければ割合は 0
        /// </summary>
        [Fact]
        public void アダプターがなければ0()
        {
            Assert.Equal(0D, AdapterSniffer.Get_読み抜けの割合(["ACGTACGTACGT", "TTTTGGGGCCCC"]).A_割合);
            Assert.Equal(0D, AdapterSniffer.Get_読み抜けの割合([]).A_割合);
        }

        #endregion
    }
}
