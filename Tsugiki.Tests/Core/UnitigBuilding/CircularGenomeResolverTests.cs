using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// CircularGenomeResolver (環の形の判定) のテスト
    /// </summary>
    public class CircularGenomeResolverTests
    {
        #region 定数

        /// <summary>
        /// 環の周長
        /// </summary>
        private const int C_周長 = 1_000;

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 1 か所あたりの平らなリードの始まりの数
        /// </summary>
        private const long C_平らな数 = 1L;

        /// <summary>
        /// 端の積み上がりの数
        /// </summary>
        private const long C_積み上がり = 80L;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 3;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 末尾の k-1 塩基が先頭と同じで、周長が 2k 以上なら環に閉じる
        /// </summary>
        [Fact]
        public void Is環に閉じる_重なりがあれば真()
        {
            var l_本体 = Get_本体();
            Assert.True(CircularGenomeResolver.Is環に閉じる(l_本体 + l_本体[..(C_k長 - 1)], C_k長));
            Assert.False(CircularGenomeResolver.Is環に閉じる(l_本体, C_k長));
            var l_短い = l_本体[..((2 * C_k長) - 1)];
            Assert.False(CircularGenomeResolver.Is環に閉じる(l_短い + l_短い[..(C_k長 - 1)], C_k長));
        }

        /// <summary>
        /// 平らな始まりには積み上がりがない
        /// </summary>
        [Fact]
        public void Get_積み上がりの位置_平らならなし()
        {
            Assert.Null(CircularGenomeResolver.Get_積み上がりの位置(Get_平ら()));
        }

        /// <summary>
        /// 一点に積み上がっていればその位置を返す
        /// </summary>
        [Fact]
        public void Get_積み上がりの位置_一点ならその位置()
        {
            var l_始まり = Get_平ら();
            l_始まり[123] = C_積み上がり;
            Assert.Equal(123, CircularGenomeResolver.Get_積み上がりの位置(l_始まり));
        }

        /// <summary>
        /// 同じくらいの積み上がりが 2 か所あれば、一点に絞れないので積み上がりとしない
        /// </summary>
        [Fact]
        public void Get_積み上がりの位置_同じくらいの山が2つならなし()
        {
            var l_始まり = Get_平ら();
            l_始まり[123] = C_積み上がり;
            l_始まり[700] = C_積み上がり - 5L;
            Assert.Null(CircularGenomeResolver.Get_積み上がりの位置(l_始まり));
        }

        /// <summary>
        /// 数が少なすぎる積み上がりは取らない
        /// </summary>
        [Fact]
        public void Get_積み上がりの位置_少なすぎればなし()
        {
            var l_始まり = new long[C_周長];
            l_始まり[5] = CircularGenomeResolver.C_積み上がりの最小数 - 1L;
            Assert.Null(CircularGenomeResolver.Get_積み上がりの位置(l_始まり));
        }

        /// <summary>
        /// どちらの鎖にも積み上がりがなければ環状
        /// </summary>
        [Fact]
        public void Get_形を決めた環_積み上がりがなければ環状()
        {
            var l_本体 = Get_本体();
            var l_結果 = CircularGenomeResolver.Get_形を決めた環(l_本体, Get_平ら(), Get_平ら());
            Assert.Equal(配列の形.環状, l_結果.A_形);
            Assert.Equal(l_本体, l_結果.A_配列);
        }

        /// <summary>
        /// 分子の端が残らない (Tn5 の) ライブラリでは、両鎖とも積み上がりがなくても環状とは書かずに保留する
        /// </summary>
        [Fact]
        public void Get_形を決めた環の全体_端の消えるライブラリなら保留()
        {
            var l_始まり = new リードの始まり(Get_平ら(), Get_平ら(), [.. Enumerable.Repeat(true, C_周長)]);
            Assert.Equal(配列の形.環状, CircularGenomeResolver.Get_形を決めた環の全体(Get_本体(), l_始まり, p_Is継ぎ目に枝: false).A_形);
            var l_結果 = CircularGenomeResolver.Get_形を決めた環の全体(Get_本体(), l_始まり, p_Is継ぎ目に枝: false, p_Is端の消えるライブラリ: true);
            Assert.Equal(配列の形.保留, l_結果.A_形);
            Assert.True(l_結果.A_Is端の消えるライブラリ);
        }

        /// <summary>
        /// 分子の端が残らないライブラリでも、片方の鎖の積み上がり (headful 型の詰め始め) があれば環状のまま
        /// </summary>
        [Fact]
        public void Get_形を決めた環の全体_端の消えるライブラリでも片方の鎖の積み上がりなら環状()
        {
            var l_順鎖 = Get_平ら();
            l_順鎖[300] = C_積み上がり;
            var l_始まり = new リードの始まり(l_順鎖, Get_平ら(), [.. Enumerable.Repeat(true, C_周長)]);
            Assert.Equal(配列の形.環状, CircularGenomeResolver.Get_形を決めた環の全体(Get_本体(), l_始まり, p_Is継ぎ目に枝: false, p_Is端の消えるライブラリ: true).A_形);
        }

        /// <summary>
        /// 片方の鎖だけの積み上がり (headful 型の環状順列) は環状のまま
        /// </summary>
        [Fact]
        public void Get_形を決めた環_片方の鎖だけなら環状()
        {
            var l_順鎖 = Get_平ら();
            l_順鎖[300] = C_積み上がり;
            Assert.Equal(配列の形.環状, CircularGenomeResolver.Get_形を決めた環(Get_本体(), l_順鎖, Get_平ら()).A_形);
        }

        /// <summary>
        /// 順鎖が a、逆鎖が a+r-1 に積み上がれば、r 塩基の末端反復を持つ線状ゲノムとして a から書く
        /// </summary>
        [Fact]
        public void Get_形を決めた環_両端の積み上がりは末端反復()
        {
            const int l_a = 900;
            const int l_r = 150;
            var l_本体 = Get_本体();
            var l_順鎖 = Get_平ら();
            var l_逆鎖 = Get_平ら();
            l_順鎖[l_a] = C_積み上がり;
            l_逆鎖[(l_a + l_r - 1) % C_周長] = C_積み上がり;

            var l_結果 = CircularGenomeResolver.Get_形を決めた環(l_本体, l_順鎖, l_逆鎖);

            Assert.Equal(配列の形.末端反復, l_結果.A_形);
            Assert.Equal(l_r, l_結果.A_末端反復長);
            var l_回転 = l_本体[l_a..] + l_本体[..l_a];
            Assert.Equal(l_回転 + l_回転[..l_r], l_結果.A_配列);
            Assert.Equal(l_結果.A_配列[..l_r], l_結果.A_配列[^l_r..]);
        }

        /// <summary>
        /// 逆鎖の積み上がりが順鎖のすぐ手前なら、末端反復なしでそこで切れる線状
        /// </summary>
        [Fact]
        public void Get_形を決めた環_すぐ手前なら線状()
        {
            const int l_a = 10;
            var l_本体 = Get_本体();
            var l_順鎖 = Get_平ら();
            var l_逆鎖 = Get_平ら();
            l_順鎖[l_a] = C_積み上がり;
            l_逆鎖[l_a - 1] = C_積み上がり;

            var l_結果 = CircularGenomeResolver.Get_形を決めた環(l_本体, l_順鎖, l_逆鎖);

            Assert.Equal(配列の形.線状, l_結果.A_形);
            Assert.Equal(l_本体[l_a..] + l_本体[..l_a], l_結果.A_配列);
        }

        /// <summary>
        /// 末端反復が周長の半分を超える形は不自然なので保留する
        /// </summary>
        [Fact]
        public void Get_形を決めた環_反復が長すぎれば保留()
        {
            var l_本体 = Get_本体();
            var l_順鎖 = Get_平ら();
            var l_逆鎖 = Get_平ら();
            l_順鎖[0] = C_積み上がり;
            l_逆鎖[700] = C_積み上がり;

            var l_結果 = CircularGenomeResolver.Get_形を決めた環(l_本体, l_順鎖, l_逆鎖);

            Assert.Equal(配列の形.保留, l_結果.A_形);
            Assert.Equal(l_本体, l_結果.A_配列);
        }

        /// <summary>
        /// 環に閉じない配列は、順鎖が先頭、逆鎖が末尾にちょうど積み上がるときだけ線状とし、配列は変えない
        /// </summary>
        /// <param name="p_順鎖の位置">順鎖の積み上がりの位置 (負ならなし)</param>
        /// <param name="p_逆鎖の位置">逆鎖の積み上がりの、末尾からの位置 (負ならなし)</param>
        /// <param name="p_Is線状">線状と決まるか</param>
        [Theory]
        [InlineData(0, 0, true)]
        [InlineData(0, -1, false)]
        [InlineData(-1, 0, false)]
        [InlineData(1, 0, false)]
        [InlineData(0, 1, false)]
        [InlineData(-1, -1, false)]
        public void Get_形を決めた線_両端ちょうどの積み上がりだけ線状(int p_順鎖の位置, int p_逆鎖の位置, bool p_Is線状)
        {
            var l_配列 = Get_本体();
            var l_順鎖 = Get_平ら();
            var l_逆鎖 = Get_平ら();
            if (p_順鎖の位置 >= 0)
            {
                l_順鎖[p_順鎖の位置] = C_積み上がり;
            }

            if (p_逆鎖の位置 >= 0)
            {
                l_逆鎖[^(p_逆鎖の位置 + 1)] = C_積み上がり;
            }

            var l_結果 = CircularGenomeResolver.Get_形を決めた線(l_配列, l_順鎖, l_逆鎖);

            Assert.Equal(p_Is線状 ? 配列の形.線状 : 配列の形.断片, l_結果.A_形);
            Assert.Equal(p_Is線状, l_結果.A_Is両端で決めた);
            Assert.Equal(l_配列, l_結果.A_配列);
        }

        /// <summary>
        /// 両端が分子の端で、先頭と末尾に同じ配列が下限以上あれば、その長さを末端反復として書く
        /// </summary>
        /// <param name="p_反復長">両端の同じ配列の長さ</param>
        /// <param name="p_書く長さ">書く末端反復の長さ</param>
        [Theory]
        [InlineData(8, 0)]
        [InlineData(9, 9)]
        [InlineData(12, 12)]
        [InlineData(200, 200)]
        public void Get_形を決めた線_両端の同じ配列は末端反復(int p_反復長, int p_書く長さ)
        {
            // 反復の手前の塩基を先頭側の続きと変え、ちょうどの長さにする
            var l_本体 = Get_本体();
            var l_配列 = "C" + l_本体[1..p_反復長] + "A" + l_本体[(p_反復長 + 1)..^(p_反復長 + 1)] + "G" + "C" + l_本体[1..p_反復長];
            var l_順鎖 = Get_平ら();
            var l_逆鎖 = Get_平ら();
            l_順鎖[0] = C_積み上がり;
            l_逆鎖[^1] = C_積み上がり;

            var l_結果 = CircularGenomeResolver.Get_形を決めた線(l_配列, l_順鎖, l_逆鎖);

            Assert.Equal(p_書く長さ > 0 ? 配列の形.末端反復 : 配列の形.線状, l_結果.A_形);
            Assert.Equal(p_書く長さ, l_結果.A_末端反復長);
            Assert.Equal(l_配列, l_結果.A_配列);
        }

        /// <summary>
        /// 短い配列では、両端に積み上がっても決めない
        /// </summary>
        [Fact]
        public void Get_形を決めた線_短ければ決めない()
        {
            var l_長さ = CircularGenomeResolver.C_線状と決める最短 - 1;
            var l_順鎖 = Get_平ら()[..l_長さ];
            var l_逆鎖 = Get_平ら()[..l_長さ];
            l_順鎖[0] = C_積み上がり;
            l_逆鎖[^1] = C_積み上がり;

            Assert.Equal(配列の形.断片, CircularGenomeResolver.Get_形を決めた線(Get_本体()[..l_長さ], l_順鎖, l_逆鎖).A_形);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数で作った環の本体
        /// </summary>
        /// <returns>周長の塩基列</returns>
        private static string Get_本体()
        {
            var l_乱数 = new Random(C_乱数の種);
            return new string([.. Enumerable.Range(0, C_周長).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)])]);
        }

        /// <summary>
        /// どの位置にも同じ数だけリードが始まる並び
        /// </summary>
        /// <returns>位置ごとの始まりの数</returns>
        private static long[] Get_平ら()
        {
            return [.. Enumerable.Repeat(C_平らな数, C_周長)];
        }

        #endregion
    }
}
