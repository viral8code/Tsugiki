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
        /// 12 塩基に届かない重なりは、8 塩基以上なら返し、7 塩基以下は返さない
        /// </summary>
        [Theory]
        [InlineData(11, 11)]
        [InlineData(8, 8)]
        [InlineData(7, null)]
        public void Get_重なり_短い重なりは8塩基から(int p_重なり, int? p_正解)
        {
            var (l_R1, l_R2) = Get_組(Get_断片(300, 5), 150, p_重なり);
            Assert.Equal(p_正解, PairMerger.Get_重なり(l_R1, l_R2));
        }

        /// <summary>
        /// 12 塩基以上の位置があれば、短い位置も合っていても 12 塩基以上の方。短い位置が 2 つ合えば決めない
        /// </summary>
        [Fact]
        public void Get_重なり_長い方を先に見て_短い位置が2つなら決めない()
        {
            // 末尾 20 塩基の始め 9 塩基と終わり 9 塩基が同じなら、20 塩基でも 9 塩基でも合う
            const string c_端 = "ACGTTGCAA" + "GG" + "ACGTTGCAA";
            Assert.Equal(20, PairMerger.Get_重なり(Get_断片(100, 6) + c_端, Util.V_逆相補(c_端 + Get_断片(100, 7))));

            // 2 塩基の繰り返し 10 塩基は、8 塩基ずらしても合う
            const string c_繰り返し = "CACACACACA";
            Assert.Null(PairMerger.Get_重なり("GGTT" + c_繰り返し, Util.V_逆相補(c_繰り返し + "GGTT")));
        }

        /// <summary>
        /// 短い重なりの長さは、重ならない組も含めた全部の組の半分以上で同じときだけ使う
        /// </summary>
        [Fact]
        public void Get_短い型_全部の組の半分以上()
        {
            Assert.Equal(290, PairMerger.Get_短い型(new Dictionary<int, int> { [290] = 10, [291] = 1 }, 20));
            Assert.Null(PairMerger.Get_短い型(new Dictionary<int, int> { [290] = 9 }, 20));
            Assert.Null(PairMerger.Get_短い型(new Dictionary<int, int> { [290] = 4 }, 4));
        }

        /// <summary>
        /// 本当の重なりが 7 塩基なら、1 塩基欠けて 8 塩基で重なるリードがあっても繋がない
        /// </summary>
        [Fact]
        public void Get_型群_下限に足りない所で欠けたリードだけを使わない()
        {
            Assert.Empty(Get_型群(7, 90, 10));
        }

        /// <summary>
        /// 本当の重なりが 11 塩基なら、1 塩基欠けて 12 塩基で重なるリードの長さは使わず、11 塩基の長さで繋ぐ
        /// </summary>
        [Fact]
        public void Get_型群_短い重なりで決まれば長い側を使わない()
        {
            var l_型 = Get_型群(11, 90, 10);
            var (l_鍵, l_長さ, l_Is短い) = Assert.Single(l_型);
            Assert.Equal(289, l_長さ);
            Assert.True(l_Is短い);
            Assert.True(PairMerger.Is型に合う(l_型, l_鍵, 289, 11));
            Assert.False(PairMerger.Is型に合う(l_型, l_鍵, 288, 12));
        }

        /// <summary>
        /// 12 塩基以上で選んだ長さは、今までどおり 12 塩基以上の組だけに使う
        /// </summary>
        [Fact]
        public void Is型に合う_長い側で選んだ長さは長い組だけ()
        {
            var l_型 = Get_型群(20, 100, 0);
            var (l_鍵, l_長さ, l_Is短い) = Assert.Single(l_型);
            Assert.False(l_Is短い);
            Assert.True(PairMerger.Is型に合う(l_型, l_鍵, l_長さ, 20));
            Assert.False(PairMerger.Is型に合う(l_型, l_鍵, l_長さ, 9));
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

        /// <summary>
        /// 乱数の断片
        /// </summary>
        private static string Get_断片(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 断片の両端から同じ長さだけ読み、真ん中で p_重なり 塩基重なる組 (断片は要る長さに切る)
        /// </summary>
        private static (string A_R1, string A_R2) Get_組(string p_断片, int p_リード長, int p_重なり)
        {
            var l_断片 = p_断片[..((2 * p_リード長) - p_重なり)];
            return (l_断片[..p_リード長], Util.V_逆相補(l_断片[^p_リード長..]));
        }

        /// <summary>
        /// 組の少ない鍵は、ほとんどの組がすでに繋がるライブラリで、3 組以上かつ鍵の組の半分以上が同じ長さのときだけ足す
        /// </summary>
        [Theory]
        [InlineData(3, 4, 100, 130, true)]
        [InlineData(2, 2, 100, 130, false)]
        [InlineData(3, 7, 100, 130, false)]
        [InlineData(3, 4, 60, 130, false)]
        public void Get_少ない型群_半分以上が繋がるライブラリだけ(int p_同じ長さ, int p_鍵の組, int p_繋がる数, int p_総数, bool p_Is足す)
        {
            Dictionary<string, Dictionary<int, int>> l_回数 = new() { ["多"] = new() { [400] = p_繋がる数, [390] = 4 }, ["少"] = new() { [403] = p_同じ長さ } };
            var l_型 = PairMerger.Get_型群(l_回数, new Dictionary<string, Dictionary<int, int>>(), _ => p_総数);
            Assert.Equal([("多", 400, false)], l_型);

            // 型が決まった鍵 (多) の 390 塩基は、3 組以上あっても足さない
            var l_足す型 = PairMerger.Get_少ない型群(l_型, l_回数, new Dictionary<string, Dictionary<int, int>>(), l_回数, x => x == "少" ? p_鍵の組 : 5, p_総数);
            Assert.Equal(p_Is足す ? [("少", 403, false)] : [], l_足す型);
        }

        /// <summary>
        /// 重なり p_重なり 塩基の組を、正しいもの p_正しい数 と、R1 の途中が 1 塩基欠けたもの p_欠けた数 だけ数えて、繋ぐ長さを決める
        /// </summary>
        private static HashSet<(string A_鍵, int A_長さ, bool A_Is短い)> Get_型群(int p_重なり, int p_正しい数, int p_欠けた数)
        {
            var l_断片 = Get_断片(300, 5)[..(300 - p_重なり)];
            var l_欠けた断片 = l_断片.Remove(60, 1);
            var l_R2 = Util.V_逆相補(l_断片[^150..]);
            Dictionary<string, Dictionary<int, int>> l_長い = [];
            Dictionary<string, Dictionary<int, int>> l_短い = [];
            foreach (var (l_R1, l_数) in new[] { (l_断片[..150], p_正しい数), (l_欠けた断片[..150], p_欠けた数), })
            {
                if (l_数 > 0 && PairMerger.Get_重なり(l_R1, l_R2) is { } l_重なり)
                {
                    var l_回数 = l_重なり >= PairMerger.C_重なりの下限 ? l_長い : l_短い;
                    var l_鍵 = PairMerger.Get_鍵(l_R1, l_R2)!;
                    _ = l_回数.TryAdd(l_鍵, []);
                    l_回数[l_鍵][300 - l_重なり] = l_数;
                }
            }

            return PairMerger.Get_型群(l_長い, l_短い, _ => p_正しい数 + p_欠けた数);
        }
    }
}
