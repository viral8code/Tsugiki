using System.Text;
using Tsugiki.Cores.LongRead;
using Tsugiki.IO;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// タイル状のアンプリコンの組み立てのテスト (誤りを混ぜた模擬のリードで組み立てる)
    /// </summary>
    public class AmpliconAssemblerTests
    {
        #region 定数

        private const int C_アンプリコンの長さ = 400;

        private const int C_間隔 = 300;

        private const int C_プライマーの長さ = 22;

        private const int C_アンプリコンの数 = 8;

        private const int C_深さ = 30;

        private const double C_誤り率 = 0.02D;

        #endregion

        #region 公開メソッド

        [Fact]
        public void 重なるアンプリコンは両端のプライマーを除いた1本になる()
        {
            var (l_ゲノム, l_プライマー群, l_リード群) = Get_模擬のデータ(-1);

            var l_結果 = AmpliconAssembler.Get_配列群(l_リード群, l_プライマー群, 2);

            var l_配列 = Assert.Single(l_結果);
            var l_正解 = l_ゲノム[C_プライマーの長さ..^C_プライマーの長さ];
            Assert.InRange(l_配列.A_配列.Length, l_正解.Length - 3, l_正解.Length + 3);
            Assert.Contains(l_正解[30..^30], l_配列.A_配列, StringComparison.Ordinal);
        }

        [Fact]
        public void 読めなかったアンプリコンの所では切る()
        {
            var (_, l_プライマー群, l_リード群) = Get_模擬のデータ(3);

            var l_結果 = AmpliconAssembler.Get_配列群(l_リード群, l_プライマー群, 2);

            Assert.Equal(2, l_結果.Count);
        }

        [Fact]
        public void プライマーはFASTAと配列の列を持つ表から読む()
        {
            var l_表 = PrimerReader.Get_解釈した行(["MN908947.3\t25\t50\tSARS-CoV-2_1_LEFT\t1\t+\tAACAAACCAACCAACTTTCGATCTC", "name\tpool\tseq", "x_1_RIGHT\tp1\tCATCTTTAAGATGTTGACGTGCCTC"]);
            var l_fasta = PrimerReader.Get_解釈した行([">a_LEFT", "ACGTACGTAC", "GTACGTRY"]);
            var l_位置だけ = PrimerReader.Get_解釈した行(["MN908947.3\t30\t54\tnCoV-2019_1_LEFT\t1\t+"]);

            Assert.Equal([1, -1], l_表.Select(x => x.A_向き));
            Assert.Equal("ACGTACGTACGTACGTRY", Assert.Single(l_fasta).A_配列);
            Assert.Empty(l_位置だけ);
        }

        [Fact]
        public void 端のプライマーは違いがあっても見つかる()
        {
            const string C_プライマー = "AACAAACCAACCAACTTTCGATCTC";
            var l_trimmer = new PrimerTrimmer([new プライマー(C_プライマー, 1)]);
            var l_リード = "GGTTGG" + C_プライマー.Remove(10, 1) + Get_乱数の配列(200, 9);

            var l_当たり = l_trimmer.Get_プライマー(LongSequence.Get_符号列(l_リード));

            Assert.NotNull(l_当たり);
            Assert.Equal(6 + C_プライマー.Length - 1, l_当たり.Value.A_終わり);
        }

        #endregion

        #region 内部メソッド

        private static (string A_ゲノム, List<プライマー> A_プライマー群, List<byte[]> A_リード群) Get_模擬のデータ(int p_読めないアンプリコン)
        {
            var l_ゲノム = Get_乱数の配列(((C_アンプリコンの数 - 1) * C_間隔) + C_アンプリコンの長さ, 71);
            var l_乱数 = new Random(72);
            List<プライマー> l_プライマー群 = [];
            List<byte[]> l_リード群 = [];
            for (var l_番 = 0; l_番 < C_アンプリコンの数; l_番++)
            {
                var l_産物 = l_ゲノム.Substring(l_番 * C_間隔, C_アンプリコンの長さ);
                l_プライマー群.Add(new プライマー(l_産物[..C_プライマーの長さ], 1));
                l_プライマー群.Add(new プライマー(Get_逆相補(l_産物[^C_プライマーの長さ..]), -1));
                for (var l_本 = 0; l_本 < C_深さ && l_番 != p_読めないアンプリコン; l_本++)
                {
                    var l_読み = Get_リード(l_産物, l_乱数);
                    l_リード群.Add(LongSequence.Get_符号列(l_本 % 2 == 0 ? l_読み : Get_逆相補(l_読み)));
                }
            }

            return (l_ゲノム, l_プライマー群, l_リード群);
        }

        private static string Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)])]);
        }

        private static string Get_逆相補(string p_配列)
        {
            return LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列)));
        }

        private static string Get_リード(string p_配列, Random p_乱数)
        {
            var l_結果 = new StringBuilder();
            foreach (var l_塩基 in p_配列)
            {
                var l_値 = p_乱数.NextDouble();
                if (l_値 < C_誤り率 / 3)
                {
                    continue;
                }

                _ = l_結果.Append(l_値 < 2 * C_誤り率 / 3 ? "ACGT"[p_乱数.Next(4)] : l_塩基);
                if (l_値 >= 2 * C_誤り率 / 3 && l_値 < C_誤り率)
                {
                    _ = l_結果.Append("ACGT"[p_乱数.Next(4)]);
                }
            }

            return l_結果.ToString();
        }

        #endregion
    }
}
