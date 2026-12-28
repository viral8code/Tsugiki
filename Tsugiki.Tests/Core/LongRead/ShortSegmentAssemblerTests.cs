using System.IO.Compression;
using System.Text;
using Tsugiki.Cores.LongRead;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 短い分節を後から組むテスト
    /// </summary>
    public class ShortSegmentAssemblerTests
    {
        #region 定数

        /// <summary>
        /// 長い分節の長さ
        /// </summary>
        private const int C_長い分節 = 2300;

        /// <summary>
        /// 短い分節の長さ
        /// </summary>
        private const int C_短い分節 = 890;

        #endregion

        #region 公開メソッド

        [Fact]
        public void 長いリードの下限より短い分節を後ろに足す()
        {
            var l_長い = Get_乱数の配列(C_長い分節, 1);
            var l_短い = Get_乱数の配列(C_短い分節, 2);
            var l_集まり = new LongReadSet(Get_丸ごとのリード群(l_長い, 100, 3), 2);
            var l_本体 = LongReadAssembler.Get_配列群(l_集まり);

            var l_足す = Get_足した配列群(l_本体, l_集まり, 1D, Get_丸ごとのリード群(l_短い, 80, 4), 1D, 2);

            _ = Assert.Single(l_本体);
            var l_配列 = Assert.Single(l_足す);
            Assert.True(l_配列.A_配列 == l_短い || l_配列.A_配列 == Get_逆相補(l_短い));
            Assert.Equal(2, l_配列.A_混入!.A_成分番号);
            Assert.InRange(l_配列.A_混入.A_相対深さ!.Value, 0.6D, 1D);
            Assert.False(l_配列.A_混入.A_Is混入の疑い);
        }

        // 本体の一部を読んだ短いリードと、本体の 1 割の深さしかない別の配列
        [Theory]
        [InlineData(true, 100)]
        [InlineData(false, 10)]
        public void 本体で説明できるリードと浅い配列は足さない(bool p_Is本体の一部, int p_本数)
        {
            var l_長い = Get_乱数の配列(C_長い分節, 5);
            var l_短い = p_Is本体の一部 ? l_長い[700..1500] : Get_乱数の配列(C_短い分節, 6);
            var l_集まり = new LongReadSet(Get_丸ごとのリード群(l_長い, 100, 7), 2);

            Assert.Empty(Get_足した配列群(LongReadAssembler.Get_配列群(l_集まり), l_集まり, 1D, Get_丸ごとのリード群(l_短い, p_本数, 8), 1D, 2));
        }

        // 短いリードを 1 割だけ読み込んだなら、元の深さは 10 倍
        [Fact]
        public void 間引いた割合で深さを直して比べる()
        {
            var l_長い = Get_乱数の配列(C_長い分節, 9);
            var l_集まり = new LongReadSet(Get_丸ごとのリード群(l_長い, 100, 10), 2);

            var l_足す = Get_足した配列群(LongReadAssembler.Get_配列群(l_集まり), l_集まり, 1D, Get_丸ごとのリード群(Get_乱数の配列(C_短い分節, 11), 10, 12), 0.1D, 2);

            Assert.InRange(Assert.Single(l_足す).A_混入!.A_相対深さ!.Value, 0.7D, 1.2D);
        }

        [Fact]
        public void 長いリードが無くても短い分節だけで組む()
        {
            var l_短い = Get_乱数の配列(C_短い分節, 13);

            var l_配列 = Assert.Single(Get_足した配列群([], new LongReadSet([], 2), 1D, Get_丸ごとのリード群(l_短い, 60, 14), 1D, 2));

            Assert.True(l_配列.A_配列 == l_短い || l_配列.A_配列 == Get_逆相補(l_短い));
            Assert.Equal(1, l_配列.A_混入!.A_成分番号);
        }

        // 短い分節の丸ごとのリードは短い側にしかなく、長い側には 2 つくっついたリードだけがある
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 短い分節どうしがくっついた配列は短いリードで組んだ配列に置き換える(bool p_Is逆向き)
        {
            var l_長い = Get_乱数の配列(C_長い分節, 15);
            var l_短い = Get_乱数の配列(C_短い分節, 16);
            var l_くっついた = l_短い + (p_Is逆向き ? Get_逆相補(l_短い) : l_短い);
            var l_集まり = new LongReadSet([.. Get_丸ごとのリード群(l_長い, 100, 17), .. Get_丸ごとのリード群(l_くっついた, 12, 18)], 2);
            var l_本体 = LongReadAssembler.Get_配列群(l_集まり);

            var l_すべて = ShortSegmentAssembler.Get_短い分節を足した配列群(l_本体, l_集まり, 1D, Get_丸ごとのリード群(l_短い, 80, 19), 1D, 2);

            // 逆向きの方は、先の組み立てで継ぎ目が切れて 1,000 塩基に届かず、出てこない
            Assert.Equal(p_Is逆向き ? 1 : 2, l_本体.Count);
            Assert.Equal(2, l_すべて.Count);
            Assert.Equal(l_本体[0], l_すべて[0]);
            Assert.True(l_すべて[1].A_配列 == l_短い || l_すべて[1].A_配列 == Get_逆相補(l_短い));
        }

        [Fact]
        public void 読み込みは千塩基を境に2つの群へ分ける()
        {
            var l_パス = Path.Combine(Path.GetTempPath(), Path.GetRandomFileName() + ".fastq.gz");
            try
            {
                // 品質の低いリード (最後の 1 本) はどちらにも入れない
                int[] l_長さ群 = [299, 300, 999, 1000, 5000, 5000];
                using (var l_書き込み = new StreamWriter(new GZipStream(File.Create(l_パス), CompressionLevel.Fastest), new UTF8Encoding(false)))
                {
                    for (var l_番 = 0; l_番 < l_長さ群.Length; l_番++)
                    {
                        l_書き込み.Write($"@r{l_番}\n{Get_乱数の配列(l_長さ群[l_番], 30 + l_番)}\n+\n{new string(l_番 == 5 ? '#' : 'I', l_長さ群[l_番])}\n");
                    }
                }

                var (l_長い群, l_長い割合, l_短い群, l_短い割合) = LongReadLoader.Get_長短のリード群(l_パス);

                Assert.Equal([1000, 5000], l_長い群.Select(static x => x.Length));
                Assert.Equal([300, 999], l_短い群.Select(static x => x.Length));
                Assert.Equal((1D, 1D), (l_長い割合, l_短い割合));
                Assert.Equal(l_長い群, LongReadLoader.Get_リード群(l_パス));
            }
            finally
            {
                File.Delete(l_パス);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 後ろに足した配列だけを取り出す (先に組んだ配列はそのまま残っていることを確かめる)
        /// </summary>
        private static List<形を決めた配列> Get_足した配列群(List<形を決めた配列> p_配列群, LongReadSet p_集まり, double p_長い割合, List<byte[]> p_短いリード群, double p_短い割合, int p_スレッド数)
        {
            var l_すべて = ShortSegmentAssembler.Get_短い分節を足した配列群(p_配列群, p_集まり, p_長い割合, p_短いリード群, p_短い割合, p_スレッド数);
            Assert.Equal(p_配列群, l_すべて.Take(p_配列群.Count));
            return l_すべて[p_配列群.Count..];
        }

        /// <summary>
        /// 分節を端から端まで読んだ、誤りを混ぜたリード (向きは交互)
        /// </summary>
        /// <param name="p_配列">分節</param>
        /// <param name="p_本数">本数</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>リード</returns>
        private static List<byte[]> Get_丸ごとのリード群(string p_配列, int p_本数, int p_種)
        {
            const double C_誤り率 = 0.02D;
            var l_乱数 = new Random(p_種);
            List<byte[]> l_結果 = [];
            for (var l_番 = 0; l_番 < p_本数; l_番++)
            {
                StringBuilder l_リード = new();
                foreach (var l_塩基 in l_番 % 2 == 0 ? p_配列 : Get_逆相補(p_配列))
                {
                    var l_値 = l_乱数.NextDouble();
                    _ = l_値 < C_誤り率 / 3D ? l_リード.Append("ACGT"[l_乱数.Next(4)])
                        : l_値 < C_誤り率 * 2D / 3D ? l_リード.Append(l_塩基).Append("ACGT"[l_乱数.Next(4)])
                        : l_値 < C_誤り率 ? l_リード
                        : l_リード.Append(l_塩基);
                }

                l_結果.Add(LongSequence.Get_符号列(l_リード.ToString()));
            }

            return l_結果;
        }

        /// <summary>
        /// 逆相補の文字列
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>逆相補</returns>
        private static string Get_逆相補(string p_配列)
        {
            return LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列)));
        }

        /// <summary>
        /// 決まった種の乱数の塩基配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
