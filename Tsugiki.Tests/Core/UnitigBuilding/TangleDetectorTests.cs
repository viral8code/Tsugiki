using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 株が何本も混ざった絡みの見分けの検証
    /// </summary>
    public sealed class TangleDetectorTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 31;

        #endregion

        #region テスト

        /// <summary>
        /// 分かれ道に挟まれた短い配列の割合と、最長の割合を、k-mer の数で求める
        /// </summary>
        [Fact]
        public void 絡みと最長の割合を求める()
        {
            var l_乱数 = new Random(81);
            var (l_前, l_後) = (Get_乱数配列(l_乱数, 530), Get_乱数配列(l_乱数, 330));

            // 同じ頭 30 塩基と尾 30 塩基を分け合う、長さ 130 の枝が 2 本
            var l_配列群 = new[] { l_前, l_前[^30..] + Get_乱数配列(l_乱数, 70) + l_後[..30], l_前[^30..] + Get_乱数配列(l_乱数, 70) + l_後[..30], l_後, }.Select(static x => Get_配列(x, 1, 1D)).ToList();
            var (l_絡み, l_最長) = TangleDetector.Get_割合(l_配列群, C_k長);
            Assert.Equal(200D / 1000D, l_絡み, 6);
            Assert.Equal(500D / 1000D, l_最長, 6);

            // 片方を逆向きにしても同じ
            l_配列群[1] = Get_配列(Commons.Util.V_逆相補(l_配列群[1].A_配列), 1, 1D);
            Assert.Equal((l_絡み, l_最長), TangleDetector.Get_割合(l_配列群, C_k長));
        }

        /// <summary>
        /// 分かれ道に接しない短い配列と、浅い別の塊の絡みは数えない
        /// </summary>
        [Fact]
        public void 本体の塊の絡みだけを数える()
        {
            var l_乱数 = new Random(82);
            var (l_頭, l_尾) = (Get_乱数配列(l_乱数, 30), Get_乱数配列(l_乱数, 30));
            List<形を決めた配列> l_配列群 = [Get_配列(Get_乱数配列(l_乱数, 1_000), 1, 1D), Get_配列(Get_乱数配列(l_乱数, 100), 1, 1D)];
            l_配列群.AddRange(Enumerable.Range(0, 20).Select(_ => Get_配列(l_頭 + Get_乱数配列(l_乱数, 70) + l_尾, 2, 0.1D)));
            Assert.Equal(0D, TangleDetector.Get_割合(l_配列群, C_k長).A_絡みの割合);
            Assert.Equal((0D, 0D), TangleDetector.Get_割合([], C_k長));
        }

        /// <summary>
        /// 絡みが多く、長い 1 本もないときだけ細切れとみる
        /// </summary>
        /// <param name="p_絡み">絡みの割合</param>
        /// <param name="p_最長">最長の割合</param>
        /// <param name="p_正解">細切れか</param>
        [Theory]
        [InlineData(0.38, 0.04, true)]
        [InlineData(0.1, 0.25, true)]
        [InlineData(0.09, 0.04, false)]
        [InlineData(0.32, 0.56, false)]
        public void 細切れかを決める(double p_絡み, double p_最長, bool p_正解)
        {
            Assert.Equal(p_正解, TangleDetector.Is細切れ(p_絡み, p_最長));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 成分の番号と深さを付けた配列を作る
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <param name="p_成分">成分の番号</param>
        /// <param name="p_深さ">相対深さ</param>
        /// <returns>配列</returns>
        private static 形を決めた配列 Get_配列(string p_配列, int p_成分, double p_深さ)
        {
            return new 形を決めた配列(p_配列, 配列の形.断片) { A_混入 = new 混入の判定(p_成分, p_深さ, false) };
        }

        /// <summary>
        /// 乱数の塩基列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数配列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[p_乱数.Next(4)]));
        }

        #endregion
    }
}
