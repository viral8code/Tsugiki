using System.Text;
using Tsugiki.Cores.LongRead;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 長いリードの経路のテスト (誤りを混ぜた模擬のリードで組み立てる)
    /// </summary>
    public class LongReadAssemblerTests
    {
        #region 定数

        /// <summary>
        /// 模擬のゲノムの長さ
        /// </summary>
        private const int C_ゲノムの長さ = 12000;

        /// <summary>
        /// 模擬のリードの本数
        /// </summary>
        private const int C_本数 = 300;

        /// <summary>
        /// 模擬の誤り率 (置換・挿入・欠失を 1/3 ずつ)
        /// </summary>
        private const double C_誤り率 = 0.03D;

        #endregion

        #region 公開メソッド

        [Fact]
        public void 環状のゲノムは継ぎ目を余らせずに1本の環になる()
        {
            var l_ゲノム = Get_乱数の配列(C_ゲノムの長さ, 1);
            var l_乱数 = new Random(2);
            List<byte[]> l_リード群 = [];
            for (var l_番 = 0; l_番 < C_本数; l_番++)
            {
                var l_始まり = l_乱数.Next(l_ゲノム.Length);
                var l_長さ = l_乱数.Next(2000, 6000);
                var l_二周 = l_ゲノム + l_ゲノム;
                l_リード群.Add(Get_リード(l_二周.Substring(l_始まり, l_長さ), l_乱数));
            }

            var l_結果 = LongReadAssembler.Get_配列群(new LongReadSet(l_リード群, 2));

            var l_配列 = Assert.Single(l_結果);
            Assert.Equal(配列の形.環状, l_配列.A_形);
            Assert.Equal(C_ゲノムの長さ, l_配列.A_配列.Length);
            Assert.True(Is回転で一致(l_ゲノム, l_配列.A_配列));
        }

        [Fact]
        public void 端の決まった線状のゲノムは端から端までの1本になる()
        {
            var l_ゲノム = Get_乱数の配列(C_ゲノムの長さ, 3);
            var l_乱数 = new Random(4);
            List<byte[]> l_リード群 = [];
            for (var l_番 = 0; l_番 < C_本数; l_番++)
            {
                // 分子の端から読み始めるリード (左端か右端) と、途中で切れた分子のリードを混ぜる
                var l_長さ = l_乱数.Next(2000, 6000);
                var l_始まり = (l_番 % 4) switch
                {
                    0 => 0,
                    1 => l_ゲノム.Length - l_長さ,
                    _ => l_乱数.Next(l_ゲノム.Length - l_長さ),
                };
                var l_片 = l_ゲノム.Substring(l_始まり, l_長さ);
                l_リード群.Add(Get_リード(l_番 % 4 == 1 ? Get_逆相補(l_片) : l_番 % 4 == 0 ? l_片 : l_乱数.Next(2) == 0 ? l_片 : Get_逆相補(l_片), l_乱数));
            }

            var l_結果 = LongReadAssembler.Get_配列群(new LongReadSet(l_リード群, 2));

            var l_配列 = Assert.Single(l_結果);
            Assert.Equal(配列の形.線状, l_配列.A_形);
            Assert.True(l_配列.A_配列 == l_ゲノム || l_配列.A_配列 == Get_逆相補(l_ゲノム));
        }

        [Fact]
        public void 目印は逆相補でも同じ値になる()
        {
            var l_配列 = Get_乱数の配列(500, 5);

            var l_順 = Minimizer.Get_目印群(LongSequence.Get_符号列(l_配列)).Select(x => x >> 32).ToHashSet();
            var l_逆 = Minimizer.Get_目印群(LongSequence.Get_符号列(Get_逆相補(l_配列))).Select(x => x >> 32).ToHashSet();

            Assert.True(l_順.Intersect(l_逆).Count() >= l_順.Count * 9 / 10);
        }

        [Fact]
        public void 端の積み上がりは散らばっていても最も多い位置を返す()
        {
            var l_数 = new long[10000];
            l_数[120] = 40;
            l_数[140] = 30;
            l_数[160] = 20;
            l_数[5000] = 2;

            Assert.Equal(120, LongReadTopology.Get_端の位置(l_数, p_Is環: false));
            Assert.Null(LongReadTopology.Get_端の位置(new long[10000], p_Is環: false));
        }

        [Fact]
        public void 先頭と末尾の同じ配列は末端反復の長さになる()
        {
            var l_反復 = Get_乱数の配列(600, 6);
            var l_配列 = l_反復 + Get_乱数の配列(5000, 7) + l_反復;

            Assert.Equal(l_反復.Length, LongReadAssembler.Get_両端の反復長(l_配列), 10D);
            Assert.Equal(0, LongReadAssembler.Get_両端の反復長(Get_乱数の配列(5000, 8)));
        }

        [Fact]
        public void 両端に残ったアダプターは落とす()
        {
            var l_本体 = Get_乱数の配列(2000, 9);
            var l_リード = "AATGTACTT" + LongReadLoader.C_アダプター + l_本体 + Get_逆相補(LongReadLoader.C_アダプター) + "AAGT";

            Assert.Equal(l_本体, LongReadLoader.Get_アダプターを除いた配列(l_リード));
            Assert.Equal(l_本体, LongReadLoader.Get_アダプターを除いた配列(l_本体));
        }

        [Fact]
        public void 端の集まりが2か所にあって絞れない環は環状と決めない()
        {
            var l_順 = new long[20000];
            l_順[1000] = 500;
            l_順[9000] = 400;

            var l_形 = LongReadTopology.Get_形を決めた環(Get_乱数の配列(20000, 10), l_順, new long[20000], new int[20000]);

            Assert.Equal(配列の形.保留, l_形.A_形);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種から決まる乱数の配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 逆相補
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>逆相補</returns>
        private static string Get_逆相補(string p_配列)
        {
            return LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列)));
        }

        /// <summary>
        /// 誤りを混ぜた符号の列
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_乱数">乱数</param>
        /// <returns>リード</returns>
        private static byte[] Get_リード(string p_配列, Random p_乱数)
        {
            var l_結果 = new StringBuilder(p_配列.Length + 200);
            foreach (var l_塩基 in p_配列)
            {
                var l_値 = p_乱数.NextDouble();
                if (l_値 < C_誤り率 / 3)
                {
                    _ = l_結果.Append("ACGT"[p_乱数.Next(4)]);
                }
                else if (l_値 < C_誤り率 * 2 / 3)
                {
                    _ = l_結果.Append(l_塩基).Append("ACGT"[p_乱数.Next(4)]);
                }
                else if (l_値 >= C_誤り率)
                {
                    _ = l_結果.Append(l_塩基);
                }
            }

            return LongSequence.Get_符号列(l_結果.ToString());
        }

        /// <summary>
        /// どちらかの向きの回転と一致するか
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_配列">環の配列</param>
        /// <returns>一致すれば真</returns>
        private static bool Is回転で一致(string p_ゲノム, string p_配列)
        {
            var l_二周 = p_ゲノム + p_ゲノム;
            return l_二周.Contains(p_配列, StringComparison.Ordinal) || l_二周.Contains(Get_逆相補(p_配列), StringComparison.Ordinal);
        }

        #endregion
    }
}
