using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// SmallKGapJoiner (行き止まりの間を、k を下げて辿って繋ぐ) のテスト
    /// </summary>
    public class SmallKGapJoinerTests
    {
        #region 定数

        /// <summary>
        /// 組み上げの k 長
        /// </summary>
        private const int C_k長 = 63;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// クオリティの文字の下限
        /// </summary>
        private const int C_品質の下限 = '5';

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 隣り合うリードの重なりが組み上げの k に届かない隙間も、k を下げて繋ぐ (3 回以上出るときだけ)
        /// </summary>
        /// <param name="p_回数">同じ位置から始まるリードの数</param>
        /// <param name="p_Is繋ぐ">繋ぐか</param>
        [Theory]
        [InlineData(3, true)]
        [InlineData(2, false)]
        public void 重なりの短いリードの隙間を繋ぐ(int p_回数, bool p_Is繋ぐ)
        {
            // リードは 60 塩基おきなので、隣どうしの重なりは 40 塩基 (k=45 では切れ、31 で続く)
            var l_ゲノム = Get_乱数配列(1_000, 1);
            var l_対群 = Get_対群(l_ゲノム, 60, p_回数);
            string[] l_前 = [l_ゲノム[..450], l_ゲノム[550..],];
            var l_後 = Get_結果(l_前, l_対群, out var l_所);
            if (!p_Is繋ぐ)
            {
                Assert.Equal(l_前, l_後);
                Assert.Empty(l_所);
                return;
            }

            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(l_後));
            Assert.Equal(l_ゲノム[(450 - C_k長)..(550 + 31 + C_k長)], Assert.Single(l_所));
        }

        /// <summary>
        /// 両側が短く重なる所も、逆向きに入っていても、重なりを 1 回だけ書いて繋ぐ
        /// </summary>
        [Fact]
        public void 両側が重なる所を繋ぐ()
        {
            var l_ゲノム = Get_乱数配列(1_000, 2);
            var l_後 = Get_結果([Util.V_逆相補(l_ゲノム[..512]), l_ゲノム[500..],], Get_対群(l_ゲノム, 60, 3), out _);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(l_後));
        }

        /// <summary>
        /// 大きい k で道が 2 本以上ある所 (長さの違う 2 つの並び) は、小さい k へ進まず、繋がない
        /// </summary>
        [Fact]
        public void 大きいkで道が割れる所は繋がない()
        {
            var (l_甲, l_乙) = (Get_乱数配列(400, 3), Get_乱数配列(400, 4));
            var (l_間1, l_間2) = (Get_乱数配列(80, 5), Get_乱数配列(110, 6));
            List<リードの対> l_対群 = [.. Get_対群(l_甲 + l_間1 + l_乙, 5, 1), .. Get_対群(l_甲 + l_間2 + l_乙, 5, 1),];
            string[] l_前 = [l_甲, l_乙,];
            Assert.Equal(l_前.Order(StringComparer.Ordinal), Get_結果(l_前, l_対群, out _).Order(StringComparer.Ordinal));
        }

        /// <summary>
        /// 縦の繰り返しで、組み上げの k の道が何周もできる所は、小さい k で 1 本に見えても繋がない
        /// </summary>
        [Fact]
        public void 縦の繰り返しは繋がない()
        {
            var (l_甲, l_乙) = (Get_乱数配列(400, 7), Get_乱数配列(400, 8));
            var l_ゲノム = l_甲 + string.Concat(Enumerable.Repeat(Get_乱数配列(20, 9), 8)) + l_乙;
            string[] l_前 = [l_甲, l_乙,];
            Assert.Equal(l_前.Order(StringComparer.Ordinal), Get_結果(l_前, Get_対群(l_ゲノム, 3, 1), out _).Order(StringComparer.Ordinal));
        }

        /// <summary>
        /// 着く端が 2 つあるときは、どちらにも繋がない
        /// </summary>
        [Fact]
        public void 着く端が2つなら繋がない()
        {
            var (l_甲, l_乙, l_丙) = (Get_乱数配列(400, 10), Get_乱数配列(400, 11), Get_乱数配列(400, 12));
            List<リードの対> l_対群 = [.. Get_対群(l_甲 + l_乙, 10, 1), .. Get_対群(l_甲 + l_丙, 10, 1),];
            string[] l_前 = [l_甲, l_乙, l_丙,];
            Assert.Equal(l_前.Order(StringComparer.Ordinal), Get_結果(l_前, l_対群, out _).Order(StringComparer.Ordinal));
        }

        /// <summary>
        /// 道が別の配列の途中に入るときは繋がない
        /// </summary>
        [Fact]
        public void 別の配列の途中に入るなら繋がない()
        {
            var (l_甲, l_乙) = (Get_乱数配列(400, 13), Get_乱数配列(1_000, 14));
            string[] l_前 = [l_甲, l_乙,];
            Assert.Equal(l_前.Order(StringComparer.Ordinal), Get_結果(l_前, Get_対群(l_甲 + l_乙[500..], 10, 1), out _).Order(StringComparer.Ordinal));
        }

        /// <summary>
        /// 同じ配列の両端どうしは繋がない (環に閉じるかは別の段が決める)
        /// </summary>
        [Fact]
        public void 同じ配列の両端は繋がない()
        {
            var (l_甲, l_乙) = (Get_乱数配列(600, 15), Get_乱数配列(400, 16));
            string[] l_前 = [l_甲, l_乙,];
            Assert.Equal(l_前.Order(StringComparer.Ordinal), Get_結果(l_前, Get_対群(l_甲[300..] + Get_乱数配列(50, 17) + l_甲[..300], 10, 1), out _).Order(StringComparer.Ordinal));
        }

        /// <summary>
        /// 隙間がいくつもあるとき、スレッド数を変えても、繋いだ配列も繋いだ所の順も変わらない
        /// </summary>
        [Fact]
        public void スレッド数を変えても同じ結果になる()
        {
            // 400 塩基ごとに 20 塩基ずつ抜いた 30 本。8 本おきにリードのない境を置き、いくつかの塊に分ける
            var l_ゲノム = Get_乱数配列(12_000, 30);
            string[] l_前 = [.. Enumerable.Range(0, 30).Select(x => l_ゲノム.Substring(x * 400, 380))];
            List<リードの対> l_対群 = [.. Enumerable.Range(0, 4).SelectMany(x => Get_対群(l_ゲノム.Substring(x * 3_200, Math.Min(3_180, l_ゲノム.Length - (x * 3_200))), 5, 1))];
            var l_1本 = Get_結果(l_前, l_対群, out var l_1本の所, 1);
            var l_8本 = Get_結果(l_前, l_対群, out var l_8本の所, 8);
            Assert.Equal(4, l_1本.Count);
            Assert.Equal(26, l_1本の所.Count);
            Assert.Equal(l_1本, l_8本);
            Assert.Equal(l_1本の所, l_8本の所);
        }

        /// <summary>
        /// 端の近くの目印に当たらず、間の真ん中だけに乗るリードも集めて繋ぐ
        /// </summary>
        [Fact]
        public void 真ん中だけに乗るリードも集める()
        {
            // 端の目印に当たるリードは 600 番までしか届かない。k=25 で辿れた所まで目印を伸ばすと、510〜590 番から始まるリードも集まる
            var l_ゲノム = Get_乱数配列(1_200, 20);
            var l_後 = Get_結果([l_ゲノム[..525], l_ゲノム[675..],], Get_対群(l_ゲノム, 10, 1), out _);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(l_後));
        }

        /// <summary>
        /// クオリティの低い塩基は、道に使わない
        /// </summary>
        [Fact]
        public void クオリティの低い塩基は使わない()
        {
            var l_ゲノム = Get_乱数配列(1_000, 18);
            string[] l_前 = [l_ゲノム[..480], l_ゲノム[520..],];
            // どのリードも 500 番の塩基だけを低くする
            var l_対群 = Get_対群(l_ゲノム, 10, 1).Select((x, y) => (A_対: x, A_始め: y * 10)).Select(x => x.A_始め <= 500 && 500 < x.A_始め + C_リード長 ? x.A_対 with { A_順クオリティ = new string('I', 500 - x.A_始め) + "#" + new string('I', C_リード長 - 501 + x.A_始め) } : x.A_対).ToList();
            Assert.Equal(l_前.Order(StringComparer.Ordinal), Get_結果(l_前, l_対群, out _).Order(StringComparer.Ordinal));
            Assert.Single(Get_結果(l_前, Get_対群(l_ゲノム, 10, 1), out _));
        }

        /// <summary>
        /// 詰めた k-mer を前後に動かすと、文字で動かしたときと同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(25)]
        [InlineData(63)]
        public void 両向きのkmerの前後(int p_k長)
        {
            var l_配列 = Get_乱数配列(p_k長 + 1, 19);
            var (l_前, l_後) = (Get_詰めた値(l_配列[..^1]), Get_詰めた値(l_配列[1..]));
            Assert.Equal(l_後, l_前.Get_次("ACGT".IndexOf(l_配列[^1]), p_k長));
            Assert.Equal(l_前, l_後.Get_前("ACGT".IndexOf(l_配列[0]), p_k長));
            Assert.Equal(l_前.A_正規, Get_詰めた値(Util.V_逆相補(l_配列[..^1])).A_正規);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 文字の配列をそのまま詰めた値
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>k-mer</returns>
        private static 両向きのkmer Get_詰めた値(string p_配列)
        {
            return new 両向きのkmer(Get_値(p_配列), Get_値(Util.V_逆相補(p_配列)));

            static UInt128 Get_値(string p_文字列)
            {
                return p_文字列.Aggregate(UInt128.Zero, static (x, y) => (x << 2) | (UInt128)"ACGT".IndexOf(y));
            }
        }

        /// <summary>
        /// 繋いだ結果
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_対群">リードの対</param>
        /// <param name="p_所">繋いだ所</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>unitig 群</returns>
        private static List<string> Get_結果(string[] p_unitig群, List<リードの対> p_対群, out List<string> p_所, int p_スレッド数 = 2)
        {
            return SmallKGapJoiner.Get_繋いだunitig群([.. p_unitig群], C_k長, p_対群, static x => [.. x.Select(static _ => 100D)], p_スレッド数, out p_所);
        }

        /// <summary>
        /// ゲノムを決まった間隔で読んだ、単独のリード
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_間隔">始まりの間隔</param>
        /// <param name="p_回数">同じ位置から始まる数</param>
        /// <returns>リードの対 (相方は空)</returns>
        private static List<リードの対> Get_対群(string p_ゲノム, int p_間隔, int p_回数)
        {
            return [.. Enumerable.Range(0, ((p_ゲノム.Length - C_リード長) / p_間隔) + 1).SelectMany(x => Enumerable.Repeat(new リードの対(p_ゲノム.Substring(x * p_間隔, C_リード長), new string('I', C_リード長), string.Empty, string.Empty, C_品質の下限), p_回数))];
        }

        /// <summary>
        /// 乱数の配列を作る (種が同じなら同じ配列)
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
