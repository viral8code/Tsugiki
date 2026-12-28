using Tsugiki.Cores.LongRead;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 配列の端に残ったバーコードとプライマーの尾を落とすテスト
    /// </summary>
    public class EndTagTrimmerTests
    {
        #region 定数

        /// <summary>
        /// 分節を丸ごと増やすプライマーの尾
        /// </summary>
        private const string C_尾 = "GTTACGCGCC";

        /// <summary>
        /// 両脇の決まった配列を付けたバーコード
        /// </summary>
        private const string C_バーコード = "AAGGTTAATTGCGTCCTGTTACGAGAACTCATCAGCACCT";

        #endregion

        #region 公開メソッド

        [Theory]
        [InlineData(C_尾)]
        [InlineData("TG" + C_尾)]
        [InlineData("GTTACGAGCC")]
        [InlineData(C_バーコード + C_尾)]
        [InlineData("CTCATCAGCACCT" + C_バーコード + C_バーコード + C_尾)]
        [InlineData(C_バーコード + C_バーコード + C_バーコード + C_バーコード + C_バーコード + C_バーコード + C_尾)]
        public void 分節の端の外側に付いた配列を両端から落とす(string p_余分)
        {
            var l_分節 = "AGCAAAAGCAGG" + Get_乱数の配列(900, 1) + Get_逆相補("AGTAGAAACAAGG");

            Assert.Equal(l_分節, Get_落とした(p_余分 + l_分節 + Get_逆相補(p_余分)));
        }

        // インフルエンザでない配列では、バーコードの終わりまでを落とす
        [Fact]
        public void 分節の端がなくてもバーコードは落とす()
        {
            var l_ゲノム = Get_乱数の配列(3000, 2);

            Assert.Equal(l_ゲノム, Get_落とした("ACGT" + C_バーコード + l_ゲノム));
            Assert.Equal(l_ゲノム, Get_落とした(l_ゲノム + Get_逆相補(C_バーコード)));
        }

        [Fact]
        public void 目印のない端と内側の並びと環は触らない()
        {
            var l_ゲノム = Get_乱数の配列(1000, 3);
            var l_内側 = l_ゲノム[..500] + C_バーコード + C_尾 + "AGCAAAAGCAGG" + l_ゲノム[500..];

            Assert.Equal(l_ゲノム, Get_落とした(l_ゲノム));
            Assert.Equal(l_内側, Get_落とした(l_内側));
            Assert.Equal(C_バーコード + l_ゲノム, Get_落とした(C_バーコード + l_ゲノム, 配列の形.環状));
        }

        // 違いの位置が落とす範囲の中にあると、見出しの指す所がなくなるので落とさない
        [Theory]
        [InlineData(300, 260, 960)]
        [InlineData(30, 30, 1000)]
        public void 少数側の指す位置を落とした分だけ直す(int p_位置, int p_直した位置, int p_長さ)
        {
            形を決めた配列 l_親 = new(C_バーコード + Get_乱数の配列(960, 4), 配列の形.線状);
            形を決めた配列 l_子 = new(Get_乱数の配列(500, 5), 配列の形.線状) { A_少数側 = new 少数側の印(1, p_位置, 0.2D, default) };

            var l_結果 = EndTagTrimmer.Get_端を落とした配列群([l_親, l_子]);

            Assert.Equal(p_長さ, l_結果[0].A_配列.Length);
            Assert.Equal(p_直した位置, l_結果[1].A_少数側!.A_位置);
            Assert.Equal(l_子.A_配列, l_結果[1].A_配列);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 本だけを渡して、端を落とした塩基列
        /// </summary>
        private static string Get_落とした(string p_配列, 配列の形 p_形 = 配列の形.線状)
        {
            return Assert.Single(EndTagTrimmer.Get_端を落とした配列群([new 形を決めた配列(p_配列, p_形)])).A_配列;
        }

        /// <summary>
        /// 逆相補
        /// </summary>
        private static string Get_逆相補(string p_配列)
        {
            return LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列)));
        }

        /// <summary>
        /// 決まった種の乱数の塩基列
        /// </summary>
        private static string Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
