using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;
using Xunit;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 変わった所に触れる unitig だけを作り直しても、すべて作り直したときと同じになるかの試験
    /// </summary>
    public class UnitigBuilderPartialTests : IDisposable
    {
        #region 内部変数

        /// <summary>
        /// 索引が使う一時ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Directory.CreateTempSubdirectory("tsugiki-partial-").FullName;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 分岐・反復・閉路・折り返しの混ざる索引で k-mer を足し引きするたびに、2 通りの作り方が順も含めて同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_種の数">試す索引の数</param>
        [Theory]
        [InlineData(5, 150)]
        [InlineData(6, 150)]
        [InlineData(21, 60)]
        [InlineData(32, 40)]
        [InlineData(33, 40)]
        [InlineData(63, 60)]
        public void 一部だけの作り直しは全部の作り直しと同じ(int p_k長, int p_種の数)
        {
            var (l_一部で作った数, l_環のあった数) = (0, 0);
            for (var l_種 = 0; l_種 < p_種の数; l_種++)
            {
                var l_乱数 = new Random((1_000 * p_k長) + l_種);
                using var l_索引 = this.Get_索引(l_乱数, p_k長);
                _ = UnitigBuilder.Get_unitig群(l_索引);
                List<byte[]> l_除いた群 = [];
                for (var l_回 = 0; l_回 < 12; l_回++)
                {
                    V_変える(l_索引, l_乱数, l_除いた群, p_k長);
                    l_一部で作った数 += l_索引.A_前回 is null ? 0 : 1;
                    var l_一部 = UnitigBuilder.Get_unitig群(l_索引);
                    var l_覚えた環 = l_索引.A_前回?.A_環群.Order(StringComparer.Ordinal).ToList();
                    var l_全部 = UnitigBuilder.Get_全部作り直したunitig群(l_索引);
                    Assert.Equal(l_全部, l_一部);
                    if (l_覚えた環 is not null && l_索引.A_前回 is { } l_前回)
                    {
                        Assert.Equal(l_前回.A_環群.Order(StringComparer.Ordinal), l_覚えた環);
                        l_環のあった数 += l_覚えた環.Count > 0 ? 1 : 0;
                    }
                }
            }

            // 試したい経路を実際に通っていること
            Assert.True(l_一部で作った数 > p_種の数);
            Assert.True(l_環のあった数 > 0);
        }

        /// <summary>
        /// 続けて何度変えても (間ですべて作り直さなくても)、最後にすべて作り直したものと同じになる
        /// </summary>
        [Fact]
        public void 一部だけの作り直しを重ねても全部の作り直しと同じ()
        {
            for (var l_種 = 0; l_種 < 60; l_種++)
            {
                var l_乱数 = new Random(l_種);
                using var l_索引 = this.Get_索引(l_乱数, 21);
                var l_一部 = UnitigBuilder.Get_unitig群(l_索引);
                List<byte[]> l_除いた群 = [];
                for (var l_回 = 0; l_回 < 30; l_回++)
                {
                    V_変える(l_索引, l_乱数, l_除いた群, 21);
                    l_一部 = UnitigBuilder.Get_unitig群(l_索引);
                }

                Assert.Equal(UnitigBuilder.Get_全部作り直したunitig群(l_索引), l_一部);
            }
        }

        /// <summary>
        /// 一時ディレクトリを消す
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列に、1 塩基違い・反復・閉路・折り返し・1 種類の塩基の並びを混ぜた索引を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>索引</returns>
        private TrustedKmerIndex Get_索引(Random p_乱数, int p_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = p_k長, A_スレッド数 = 2, };
            var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, p_k長);
            var l_長さ = p_k長 <= 6 ? 40 : 400;
            var l_本体 = Get_乱数配列(p_乱数, l_長さ);
            List<byte[]> l_配列群 = [l_本体];
            for (var l_番 = 0; l_番 < 4; l_番++)
            {
                var l_違い = (byte[])l_本体.Clone();
                l_違い[p_乱数.Next(l_違い.Length)] = (byte)p_乱数.Next(Consts.塩基ID.A, Consts.塩基ID.T + 1);
                l_配列群.Add(l_違い);
            }

            // 反復 (同じ配列を別の配列で挟む)
            var l_反復 = l_本体[..(l_長さ / 3)];
            l_配列群.Add([.. Get_乱数配列(p_乱数, p_k長), .. l_反復, .. Get_乱数配列(p_乱数, p_k長)]);

            // 閉路 (頭の k-1 塩基を末尾にもう一度書く)
            foreach (var l_周長 in new[] { p_k長 + 3, 3, 1, })
            {
                var l_輪 = Get_乱数配列(p_乱数, l_周長);
                l_配列群.Add([.. Enumerable.Range(0, l_周長 + p_k長 - 1).Select(i => l_輪[i % l_周長])]);
            }

            // 折り返し (後ろ半分が前半分の逆相補) と、折り返しの環
            var l_半分 = Get_乱数配列(p_乱数, p_k長 + 5);
            byte[] l_折り返し = [.. l_半分, .. l_半分.Reverse().Select(static x => (byte)(5 - x))];
            l_配列群.Add(l_折り返し);
            l_半分 = Get_乱数配列(p_乱数, p_k長 + 2);
            l_折り返し = [.. l_半分, .. l_半分.Reverse().Select(static x => (byte)(5 - x))];
            l_配列群.Add([.. l_折り返し, .. l_折り返し[..(p_k長 - 1)]]);

            foreach (var l_配列 in l_配列群)
            {
                for (var l_位置 = 0; l_位置 + p_k長 <= l_配列.Length; l_位置++)
                {
                    l_索引.V_登録(l_配列.AsSpan(l_位置, p_k長));
                    l_索引.V_登録(l_配列.AsSpan(l_位置, p_k長));
                }
            }

            _ = l_索引.V_カットオフ(2UL);
            return l_索引;
        }

        /// <summary>
        /// 1〜4 個の k-mer を、除くか、除いたものを戻すか、新しい枝として足す
        /// </summary>
        /// <param name="p_索引">索引</param>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_除いた群">今までに除いた k-mer</param>
        /// <param name="p_k長">k 長</param>
        private static void V_変える(TrustedKmerIndex p_索引, Random p_乱数, List<byte[]> p_除いた群, int p_k長)
        {
            var l_数 = p_乱数.Next(1, 5);
            for (var l_番 = 0; l_番 < l_数; l_番++)
            {
                var l_群 = p_索引.Get_信頼kmer一覧().ToList();
                var l_手 = p_乱数.Next(4);
                if (l_手 == 0 && p_除いた群.Count > 0)
                {
                    _ = p_索引.Is成功_追加_信頼kmer(p_除いた群[p_乱数.Next(p_除いた群.Count)], 3UL);
                }
                else if (l_手 == 1 && l_群.Count > 0)
                {
                    // どれかの k-mer の次に、乱数の塩基を続ける
                    byte[] l_枝 = [.. l_群[p_乱数.Next(l_群.Count)][1..], (byte)p_乱数.Next(Consts.塩基ID.A, Consts.塩基ID.T + 1)];
                    _ = p_索引.Is成功_追加_信頼kmer(l_枝, 3UL);
                }
                else if (l_群.Count > 0)
                {
                    var l_除く = l_群[p_乱数.Next(l_群.Count)];
                    p_索引.V_除去(l_除く);
                    p_除いた群.Add(l_除く);
                }
            }

            Assert.All(p_除いた群, x => Assert.Equal(p_k長, x.Length));
        }

        /// <summary>
        /// 乱数の塩基列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基 ID の列</returns>
        private static byte[] Get_乱数配列(Random p_乱数, int p_長さ)
        {
            return [.. Enumerable.Range(0, p_長さ).Select(_ => (byte)p_乱数.Next(Consts.塩基ID.A, Consts.塩基ID.T + 1))];
        }

        #endregion
    }
}
