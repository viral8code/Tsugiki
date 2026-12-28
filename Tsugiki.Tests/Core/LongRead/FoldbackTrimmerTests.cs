using Tsugiki.Cores.LongRead;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 端の折り返しを除くテスト
    /// </summary>
    public class FoldbackTrimmerTests
    {
        #region 公開メソッド

        // 折り返しの間に、対にならない塩基 (ループ) がある場合も含む
        [Theory]
        [InlineData(1100, 0)]
        [InlineData(1100, 24)]
        [InlineData(3000, 10)]
        public void 端まで続く折り返しはどちらの端でも除く(int p_折り返しの長さ, int p_ループ)
        {
            var l_ゲノム = Get_乱数の配列(8000, 1);
            byte[] l_配列 = [.. l_ゲノム, .. Get_乱数の配列(p_ループ, 2), .. LongSequence.Get_逆相補(l_ゲノム.AsSpan(8000 - p_折り返しの長さ))];

            var l_右 = FoldbackTrimmer.Get_折り返しを除いた配列(l_配列);
            var l_左 = FoldbackTrimmer.Get_折り返しを除いた配列(LongSequence.Get_逆相補(l_配列));

            Assert.NotNull(l_右);
            Assert.NotNull(l_左);
            Assert.InRange(l_右.Length, 8000 + p_ループ - 5, 8000 + p_ループ + 5);
            Assert.InRange(l_左.Length, 8000 + p_ループ - 5, 8000 + p_ループ + 5);
            Assert.Equal(l_ゲノム[..7900], l_右[..7900]);
            Assert.Equal(l_ゲノム[..7900], LongSequence.Get_逆相補(l_左)[..7900]);
        }

        [Fact]
        public void 重なった折り返しは繰り返し除く()
        {
            var l_ゲノム = Get_乱数の配列(8000, 3);
            byte[] l_一度 = [.. l_ゲノム, .. LongSequence.Get_逆相補(l_ゲノム.AsSpan(8000 - 2000))];
            byte[] l_二度 = [.. l_一度, .. LongSequence.Get_逆相補(l_一度.AsSpan(l_一度.Length - 1000))];

            var l_結果 = FoldbackTrimmer.Get_折り返しを除いた配列(l_二度);

            Assert.NotNull(l_結果);
            Assert.InRange(l_結果.Length, 7990, 8010);
        }

        [Fact]
        public void 端のヘアピンほどの短い折り返しは残す()
        {
            var l_ゲノム = Get_乱数の配列(5000, 4);

            Assert.Null(FoldbackTrimmer.Get_折り返しを除いた配列([.. l_ゲノム, .. LongSequence.Get_逆相補(l_ゲノム.AsSpan(5000 - 300))]));
        }

        [Fact]
        public void 先へ続く内側の折り返しと離れた逆向きの繰り返しは残す()
        {
            var l_前 = Get_乱数の配列(5000, 5);
            var l_後 = Get_乱数の配列(5000, 6);
            var l_逆 = LongSequence.Get_逆相補(l_前.AsSpan(5000 - 1500));

            Assert.Null(FoldbackTrimmer.Get_折り返しを除いた配列([.. l_前, .. l_逆, .. l_後]));
            Assert.Null(FoldbackTrimmer.Get_折り返しを除いた配列([.. l_前, .. l_後, .. l_逆]));
            Assert.Null(FoldbackTrimmer.Get_折り返しを除いた配列(l_前));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種から決まる乱数の符号の列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>符号の列</returns>
        private static byte[] Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return [.. Enumerable.Range(0, p_長さ).Select(_ => (byte)l_乱数.Next(4))];
        }

        #endregion
    }
}
