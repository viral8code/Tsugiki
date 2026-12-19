using Tsugiki.Commons;
using Tsugiki.IO;

namespace Tsugiki.Tests.IO
{
    /// <summary>
    /// Tn5Sniffer (リードの先頭の Tn5 の癖) のテスト
    /// </summary>
    public class Tn5SnifferTests
    {
        #region 公開メソッド

        /// <summary>
        /// 先頭に癖の配列が多いリード群は癖が強く、癖のないリード群は弱い
        /// </summary>
        [Fact]
        public void 先頭の癖を見分ける()
        {
            var l_乱数 = new Random(3);
            var l_癖あり = Enumerable.Range(0, 2_000).Select(x => (x % 2 == 0 ? Tn5Sniffer.C_癖の配列 : Get_乱数配列(l_乱数, 9)) + Get_乱数配列(l_乱数, 60)).ToList();
            var l_癖なし = Enumerable.Range(0, 2_000).Select(_ => Get_乱数配列(l_乱数, 69)).ToList();
            Assert.True(Tn5Sniffer.Get_癖の強さ(l_癖あり) >= Tn5Sniffer.C_癖の下限);
            Assert.True(Tn5Sniffer.Get_癖の強さ(l_癖なし) < 0.1D);
        }

        /// <summary>
        /// リードがなければ測れない
        /// </summary>
        [Fact]
        public void リードがなければnull()
        {
            Assert.Null(Tn5Sniffer.Get_癖の強さ([]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の塩基列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数配列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        #endregion
    }
}
