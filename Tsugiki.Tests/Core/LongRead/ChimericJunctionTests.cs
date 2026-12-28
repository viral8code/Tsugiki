using Tsugiki.Cores.LongRead;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 端どうしがくっついたリードの継ぎ目を探して切るテスト
    /// </summary>
    public class ChimericJunctionTests
    {
        #region 定数

        /// <summary>
        /// どの分節の端にも付く配列 (PCR のプライマーの尾)
        /// </summary>
        private const string C_尾 = "GTTACGCGCCAGCAAAAGCAGG";

        #endregion

        #region 公開メソッド

        // 丸ごとのリードが少なく、越えるリードが端の 1 割を超えるときは、明らかな継ぎ目だけを切る指定では切らない
        [Theory]
        [InlineData(20, false, true)]
        [InlineData(20, true, false)]
        [InlineData(80, true, true)]
        public void 両側のリードが終わり越えるリードの相手がばらばらな所で切る(int p_丸ごとの数, bool p_Is明らかだけ, bool p_Is切る)
        {
            var l_分節群 = Enumerable.Range(0, 5).Select(static x => Get_乱数の配列(1500, x + 1)).ToArray();
            List<byte[]> l_リード群 = [];
            foreach (var l_分節 in l_分節群)
            {
                l_リード群.AddRange(Enumerable.Repeat(l_分節, p_丸ごとの数));
            }

            // 0 と 1 がくっついたリードは 5 本、0 か 1 がほかとくっついたリードはそれぞれ 6 本
            byte[] l_配列 = [.. l_分節群[0], .. l_分節群[1]];
            l_リード群.AddRange(Enumerable.Repeat(l_配列, 5));
            foreach (var l_他 in l_分節群.Skip(2))
            {
                l_リード群.AddRange(Enumerable.Repeat<byte[]>([.. l_分節群[0], .. l_他], 2));
                l_リード群.AddRange(Enumerable.Repeat<byte[]>([.. l_他, .. l_分節群[1]], 2));
            }

            var (l_断片群, l_継ぎ目群) = ChimericJunctionCutter.Get_切った断片群(new LongReadSet(l_リード群, 2), l_配列, p_Is環: false, p_Is明らかだけ, p_Is同じ分節も: false);

            _ = Assert.Single(l_継ぎ目群);
            Assert.Equal(p_Is切る ? 2 : 0, l_断片群?.Count ?? 0);
            Assert.All(l_断片群 ?? [], static x => Assert.InRange(x.Length, 1470, 1530));
        }

        // 分子の決まった所に切れ目があると両側のリードがそこで終わるが、越えるリードは同じ相手に続く (T5 など)
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 越えるリードが同じ相手に続く所は切らない(bool p_Is環)
        {
            var l_ゲノム = Get_乱数の配列(9000, 11);
            List<byte[]> l_リード群 = [.. Enumerable.Repeat(l_ゲノム[..4500], 30), .. Enumerable.Repeat(l_ゲノム[4500..], 30), .. Enumerable.Repeat(l_ゲノム[2000..7000], 10)];
            if (p_Is環)
            {
                l_リード群.AddRange(Enumerable.Repeat<byte[]>([.. l_ゲノム[7000..], .. l_ゲノム[..2000]], 10));
            }

            Assert.Null(ChimericJunctionCutter.Get_切った断片群(new LongReadSet(l_リード群, 2), l_ゲノム, p_Is環, p_Is明らかだけ: false, p_Is同じ分節も: true).A_断片群);
        }

        [Fact]
        public void 環の継ぎ目は開いて分節ごとの線にする()
        {
            var l_分節群 = Enumerable.Range(0, 5).Select(static x => Get_乱数の配列(1500, x + 21)).ToArray();
            byte[] l_環 = [.. l_分節群[0], .. l_分節群[1]];
            List<byte[]> l_リード群 = [.. l_分節群.SelectMany(static x => Enumerable.Repeat(x, 20)), .. Enumerable.Repeat(l_環, 4), .. Enumerable.Repeat<byte[]>([.. l_分節群[1], .. l_分節群[0]], 4)];
            foreach (var l_他 in l_分節群.Skip(2))
            {
                l_リード群.AddRange(l_分節群.Take(2).SelectMany(x => Enumerable.Repeat<byte[]>([.. l_他, .. x, .. l_他], 3)));
            }

            // 継ぎ目が配列の端に来ないように回しておく
            byte[] l_回した = [.. l_環.AsSpan(700), .. l_環.AsSpan(0, 700)];
            var (l_断片群, _) = ChimericJunctionCutter.Get_切った断片群(new LongReadSet(l_リード群, 2), l_回した, p_Is環: true, p_Is明らかだけ: false, p_Is同じ分節も: false);

            Assert.NotNull(l_断片群);
            Assert.Equal(2, l_断片群.Count);
            Assert.All(l_断片群, static x => Assert.InRange(x.Length, 1470, 1530));
        }

        // 越えるリードはどちらも同じ配列の中に当たるので、離れるリードはない
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 同じ分節どうしがくっついた所は両側が並ぶことで見つけて切る(bool p_Is逆向き)
        {
            var l_分節 = Get_乱数の配列(1000, 41);
            byte[] l_配列 = [.. l_分節, .. p_Is逆向き ? LongSequence.Get_逆相補(l_分節) : l_分節];
            List<byte[]> l_リード群 = [.. Enumerable.Repeat(l_分節, 100), .. Enumerable.Repeat(LongSequence.Get_逆相補(l_分節), 100), .. Enumerable.Repeat(l_配列, 3)];

            var l_集まり = new LongReadSet(l_リード群, 2);
            var (l_断片群, _) = ChimericJunctionCutter.Get_切った断片群(l_集まり, l_配列, p_Is環: false, p_Is明らかだけ: true, p_Is同じ分節も: true);

            // 末端の反復が本当に並ぶウイルスもあるので、頼まれなければ切らない
            Assert.Null(ChimericJunctionCutter.Get_切った断片群(l_集まり, l_配列, p_Is環: false, p_Is明らかだけ: true, p_Is同じ分節も: false).A_断片群);
            Assert.NotNull(l_断片群);
            Assert.Equal(2, l_断片群.Count);
            Assert.All(l_断片群, static x => Assert.InRange(x.Length, 980, 1020));
        }

        // 決まった末端を持つ分子の、末端どうしが繋がった所。両側は並ばない
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 末端どうしが繋がった所は通すリードが少なくても切らない(bool p_Is環)
        {
            var l_ゲノム = Get_乱数の配列(6000, 51);
            byte[] l_回した = [.. l_ゲノム[3000..], .. l_ゲノム[..3000]];
            List<byte[]> l_リード群 = [.. Enumerable.Repeat(l_ゲノム, 100), .. Enumerable.Repeat(l_回した, 3)];

            Assert.Null(ChimericJunctionCutter.Get_切った断片群(new LongReadSet(l_リード群, 2), l_回した, p_Is環, p_Is明らかだけ: true, p_Is同じ分節も: true).A_断片群);
        }

        [Fact]
        public void 多くの継ぎ目に共通の配列でリードを切り分ける()
        {
            var l_尾 = LongSequence.Get_符号列(C_尾);
            var l_逆の尾 = LongSequence.Get_逆相補(l_尾);
            List<byte[]> l_継ぎ目群 = [.. Enumerable.Range(0, 12).Select(x => (byte[])[.. Get_乱数の配列(40, 100 + x), .. l_逆の尾, .. l_尾, .. Get_乱数の配列(40, 200 + x)])];
            byte[] l_左 = [.. l_尾, .. Get_乱数の配列(1000, 31), .. l_逆の尾];
            byte[] l_右 = [.. l_尾, .. Get_乱数の配列(800, 32), .. l_逆の尾];

            var l_共通 = ChimericReadSplitter.Get_共通のkmer群(l_継ぎ目群);

            Assert.NotEmpty(l_共通);
            Assert.Equal([l_左, l_右], ChimericReadSplitter.Get_切り分けたリード([.. l_左, .. l_右], l_共通));
            // 端に付いた共通の配列では切らない
            Assert.Same(l_左, Assert.Single(ChimericReadSplitter.Get_切り分けたリード(l_左, l_共通)));
        }

        // 継ぎ目が少ないときと、継ぎ目ごとに配列が違うとき
        [Theory]
        [InlineData(9, true)]
        [InlineData(30, false)]
        public void 証拠が足りなければ共通の配列とみなさない(int p_継ぎ目の数, bool p_Is尾が付く)
        {
            byte[] l_尾 = p_Is尾が付く ? LongSequence.Get_符号列(C_尾) : [];

            Assert.Empty(ChimericReadSplitter.Get_共通のkmer群([.. Enumerable.Range(0, p_継ぎ目の数).Select(x => (byte[])[.. Get_乱数の配列(40, 300 + x), .. l_尾, .. Get_乱数の配列(40, 400 + x)])]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 決まった種の乱数の符号の列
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
