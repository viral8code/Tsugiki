using Tsugiki.Commons;
using Tsugiki.Cores.Preprocessing;
using Tsugiki.IO;

namespace Tsugiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// PairMerger (短く重なる R1 と R2 を繋ぐ) と AmpliconSniffer (先頭の積み上がり) のテスト
    /// </summary>
    public class PairMergerTests
    {
        /// <summary>
        /// R1 の末尾と R2 の逆相補の先頭が重なる長さを返す
        /// </summary>
        [Fact]
        public void Get_重なり_末尾どうしの重なり()
        {
            var l_乱数 = new Random(3);
            var l_断片 = string.Concat(Enumerable.Range(0, 400).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
            var l_R1 = l_断片[..210];
            var l_R2 = Util.V_逆相補(l_断片[195..]);
            Assert.Equal(15, PairMerger.Get_重なり(l_R1, l_R2));
            Assert.Null(PairMerger.Get_重なり(l_断片[..190], l_R2));
        }

        /// <summary>
        /// 同じ塩基の繰り返しのように、重なる位置が 2 つ以上あれば繋がない
        /// </summary>
        [Fact]
        public void Get_重なり_位置が2つ以上なら繋がない()
        {
            Assert.Null(PairMerger.Get_重なり("ACGT" + new string('A', 60), new string('T', 60) + "ACGT"));
        }

        /// <summary>
        /// 繋ぐ断片の長さは、組の数と割合の下限を満たすものだけ、多い順に 2 つまで
        /// </summary>
        [Fact]
        public void Get_型_多い長さだけ()
        {
            Assert.Equal([400, 398], PairMerger.Get_型(new Dictionary<int, int> { [400] = 50, [398] = 20, [390] = 4, [380] = 10 }));
            Assert.Empty(PairMerger.Get_型(new Dictionary<int, int> { [400] = 4 }));
            Assert.Empty(PairMerger.Get_型(new Dictionary<int, int> { [400] = 5, [401] = 5, [402] = 5, [403] = 5, [404] = 5, [405] = 5 }));
        }

        /// <summary>
        /// 山の数と、山から始まるリードの割合
        /// </summary>
        [Fact]
        public void Get_積み上がり_山の数と割合()
        {
            List<int> l_回数 = [.. Enumerable.Repeat(1_000, 30), .. Enumerable.Repeat(2, 1_000), .. Enumerable.Repeat(1, 5_000)];
            var (l_山, l_割合) = AmpliconSniffer.Get_積み上がり(l_回数);
            Assert.Equal(30, l_山);
            Assert.Equal(30_000D / 37_000D, l_割合, 6);
            Assert.Equal((0, 0D), AmpliconSniffer.Get_積み上がり([]));
        }
    }
}
