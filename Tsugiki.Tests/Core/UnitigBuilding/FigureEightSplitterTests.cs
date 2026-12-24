using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// FigureEightSplitter (1 つの要で繋がった 2 つの輪を分ける) のテスト
    /// </summary>
    public class FigureEightSplitterTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 要 H と 2 つの輪 X1・X2 の 8 の字は、H+X1 と H+X2 の 2 本になり、どちらも環に閉じる形で H を含む
        /// </summary>
        [Fact]
        public void 八の字は輪ごとに要を付けた2本になる()
        {
            var (l_要, l_輪1, l_輪2) = Get_8の字(80, 300, 120, 31);
            var l_結果 = FigureEightSplitter.Get_8の字を分けたunitig群([UnitigBuilder.Get_正規向き(l_要), UnitigBuilder.Get_正規向き(l_輪1), UnitigBuilder.Get_正規向き(Util.V_逆相補(l_輪2))], C_k長);
            Assert.Equal(2, l_結果.Count);
            Assert.All(l_結果, x => Assert.True(CircularGenomeResolver.Is環に閉じる(x, C_k長)));
            var l_期待 = new[] { l_要 + l_輪1[(C_k長 - 1)..], l_要 + l_輪2[(C_k長 - 1)..], }.Select(Get_環の代表).Order(StringComparer.Ordinal);
            Assert.Equal(l_期待, l_結果.Select(Get_環の代表).Order(StringComparer.Ordinal));
        }

        /// <summary>
        /// 8 の字と関係のない unitig はそのまま残る
        /// </summary>
        [Fact]
        public void 関係のないunitigは残る()
        {
            var (l_要, l_輪1, l_輪2) = Get_8の字(80, 300, 120, 32);
            var l_ほか = Get_乱数配列(150, 33);
            var l_結果 = FigureEightSplitter.Get_8の字を分けたunitig群([l_要, l_輪1, l_輪2, l_ほか], C_k長);
            Assert.Equal(3, l_結果.Count);
            Assert.Contains(l_ほか, l_結果);
        }

        /// <summary>
        /// 要に 3 本目の出口があれば 8 の字ではないので、そのまま返す
        /// </summary>
        [Fact]
        public void 出口が3本なら分けない()
        {
            var (l_要, l_輪1, l_輪2) = Get_8の字(80, 300, 120, 34);
            var l_出口 = l_要[^(C_k長 - 1)..] + Get_乱数配列(100, 35);
            List<string> l_入力 = [l_要, l_輪1, l_輪2, l_出口];
            Assert.Equal(l_入力, FigureEightSplitter.Get_8の字を分けたunitig群(l_入力, C_k長));
        }

        /// <summary>
        /// 要が 2 つの輪のどちらよりも長ければ、環の一部が 2 通りに分かれたものなので、共通の部分を 2 回書かないよう分けない
        /// </summary>
        /// <param name="p_要の長さ">要の長さ (輪は重なりを含めて長い方が 340 塩基)</param>
        /// <param name="p_本数">結果の本数</param>
        [Theory]
        [InlineData(1_000, 3)]
        [InlineData(300, 2)]
        public void 要の方が長ければ分けない(int p_要の長さ, int p_本数)
        {
            var (l_要, l_輪1, l_輪2) = Get_8の字(p_要の長さ, 340 - (2 * (C_k長 - 1)), 120, 37);
            Assert.Equal(p_本数, FigureEightSplitter.Get_8の字を分けたunitig群([l_要, l_輪1, l_輪2], C_k長).Count);
        }

        /// <summary>
        /// 輪が 1 つだけ (要の前後が同じ 1 本) なら分けない
        /// </summary>
        [Fact]
        public void 輪が1つなら分けない()
        {
            var (l_要, l_輪1, _) = Get_8の字(80, 300, 120, 36);
            List<string> l_入力 = [l_要, l_輪1];
            Assert.Equal(l_入力, FigureEightSplitter.Get_8の字を分けたunitig群(l_入力, C_k長));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 環に閉じる配列を、回し方と向きによらない代表に直す
        /// </summary>
        /// <param name="p_閉じる配列">終わりの k-1 塩基が始まりと同じ配列</param>
        /// <returns>1 周ぶんの最小回転のうち、両方の向きで小さいほう</returns>
        private static string Get_環の代表(string p_閉じる配列)
        {
            var l_本体 = p_閉じる配列[..^(C_k長 - 1)];
            var l_順 = Util.Get_最小回転(l_本体);
            var l_逆 = Util.Get_最小回転(Util.V_逆相補(l_本体));
            return string.CompareOrdinal(l_順, l_逆) <= 0 ? l_順 : l_逆;
        }

        /// <summary>
        /// 要 H と、H の終わりから出て H の始まりへ戻る 2 つの輪を作る (どれも k-1 塩基の重なりで繋がる)
        /// </summary>
        /// <param name="p_要の長さ">要の長さ</param>
        /// <param name="p_輪1の中身">輪 1 の重なりを除いた長さ</param>
        /// <param name="p_輪2の中身">輪 2 の重なりを除いた長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>要、輪 1、輪 2 (どれも H の後ろに続く向き)</returns>
        private static (string A_要, string A_輪1, string A_輪2) Get_8の字(int p_要の長さ, int p_輪1の中身, int p_輪2の中身, int p_種)
        {
            var l_要 = Get_乱数配列(p_要の長さ, p_種);
            var l_頭 = l_要[..(C_k長 - 1)];
            var l_尾 = l_要[^(C_k長 - 1)..];
            var l_輪1 = l_尾 + Get_乱数配列(p_輪1の中身, p_種 + 100) + l_頭;
            var l_輪2 = l_尾 + Get_乱数配列(p_輪2の中身, p_種 + 200) + l_頭;
            return (l_要, l_輪1, l_輪2);
        }

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        #endregion
    }
}
