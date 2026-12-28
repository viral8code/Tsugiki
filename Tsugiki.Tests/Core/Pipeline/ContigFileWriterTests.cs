using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.Pipeline
{
    /// <summary>
    /// すべてを入れた FASTA と、本体だけの FASTA を書き出すテスト
    /// </summary>
    public class ContigFileWriterTests
    {
        #region 公開メソッド

        [Fact]
        public void 本体のファイルは少数派と残りの配列だけを除き_番号と見出しは同じ()
        {
            var l_出力先 = Directory.CreateTempSubdirectory().FullName;
            try
            {
                var l_パス = ContigFileWriter.Get_書き出したパス(
                    [
                        new 形を決めた配列("AACC", 配列の形.環状),
                        new 形を決めた配列("ACGT", 配列の形.断片) { A_少数側 = new 少数側の印(1, 2, 0.2D, 泡の種類.置換) },
                        new 形を決めた配列("GGTT", 配列の形.断片) { A_混入 = new 混入の判定(2, 0.01D, true) },
                        new 形を決めた配列("TTGG", 配列の形.断片) { A_Is残りから組んだ = true },
                        new 形を決めた配列("CCAA", 配列の形.保留),
                    ],
                    l_出力先);

                Assert.Equal(
                    [
                        ">1 length=4 circular=true", "AACC",
                        ">2 length=4 variant=minor variant_of=1 variant_at=2 variant_fraction=0.200 variant_type=substitution", "ACGT",
                        ">3 length=4 topology=unknown relative_depth=0.01 component=2 contamination=suspected", "GGTT",
                        ">4 length=4 topology=unknown leftover=true", "TTGG",
                        ">5 length=4 topology=unresolved", "CCAA",
                    ],
                    File.ReadAllLines(l_パス));
                Assert.Equal(
                    [
                        ">1 length=4 circular=true", "AACC",
                        ">3 length=4 topology=unknown relative_depth=0.01 component=2 contamination=suspected", "GGTT",
                        ">5 length=4 topology=unresolved", "CCAA",
                    ],
                    File.ReadAllLines(Path.Combine(l_出力先, Consts.本体ファイル名)));
            }
            finally
            {
                Directory.Delete(l_出力先, recursive: true);
            }
        }

        #endregion
    }
}
