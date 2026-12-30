using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// LeftoverAssembler (出力に乗らないリードだけを小さい k で別に組む) のテスト
    /// </summary>
    public class LeftoverAssemblerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// クオリティの文字の下限
        /// </summary>
        private const int C_品質の下限 = '5';

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), "tsugiki_leftover_tests_" + Guid.NewGuid().ToString("N"));

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 出力に無い浅い分節を 1 本に組み、出力に乗る対は残りに数えない
        /// </summary>
        [Fact]
        public void Get_残りの組み立て_落ちた分節を組む()
        {
            var l_本体 = Get_乱数配列(1_000, 71);
            var l_分節 = Get_乱数配列(900, 72);
            var l_足す群 = this.Get_足した配列([l_本体], [.. Get_対群(l_本体, 10), .. Get_対群(l_分節, 10)], out var l_残った数);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_分節)], l_足す群.Select(UnitigBuilder.Get_正規向き));
            Assert.Equal(Get_対群(l_分節, 10).Count, l_残った数);
        }

        /// <summary>
        /// 回文の真ん中で折り返す配列は、片側だけを 1 回足す
        /// </summary>
        [Fact]
        public void Get_残りの組み立て_折り返しは片側だけ足す()
        {
            var l_腕 = Get_乱数配列(600, 75);
            var l_足す群 = this.Get_足した配列([Get_乱数配列(2_000, 73)], Get_対群(l_腕 + Util.V_逆相補(l_腕), 5), out _);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_腕), UnitigBuilder.Get_正規向き(Assert.Single(l_足す群)));
        }

        /// <summary>
        /// 500 塩基に届かない配列は足さない
        /// </summary>
        /// <param name="p_長さ">分節の長さ</param>
        /// <param name="p_足す数">足す数</param>
        [Theory]
        [InlineData(500, 1)]
        [InlineData(499, 0)]
        public void Get_残りの組み立て_短い配列は足さない(int p_長さ, int p_足す数)
        {
            Assert.Equal(p_足す数, this.Get_足した配列([Get_乱数配列(1_000, 73)], Get_対群(Get_乱数配列(p_長さ, 74), 1), out _).Count);
        }

        /// <summary>
        /// 2 回しか出ない k-mer は使わない
        /// </summary>
        /// <param name="p_回数">同じ対を繰り返す回数</param>
        /// <param name="p_足す数">足す数</param>
        [Theory]
        [InlineData(3, 1)]
        [InlineData(2, 0)]
        public void Get_残りの組み立て_下限に届かないkmerは使わない(int p_回数, int p_足す数)
        {
            // 100 塩基のリードを 76 塩基ずつずらすと、どの 25-mer もちょうど 1 本に入る
            var l_分節 = Get_乱数配列(100 + (76 * 9), 75);
            var l_対群 = Enumerable.Range(0, 10).Select(x => Get_対(l_分節.Substring(76 * x, C_リード長), string.Empty)).ToList();
            Assert.Equal(p_足す数, this.Get_足した配列([Get_乱数配列(1_000, 76)], [.. Enumerable.Repeat(l_対群, p_回数).SelectMany(static x => x)], out _).Count);
        }

        /// <summary>
        /// 片方だけが出力に乗る対は、残りとみない
        /// </summary>
        [Fact]
        public void Get_残りの組み立て_片方が乗る対は使わない()
        {
            var l_本体 = Get_乱数配列(1_000, 77);
            var l_分節 = Get_乱数配列(900, 78);
            var l_対群 = Get_対群(l_分節, 10).Select(x => x with { A_逆リード = l_本体[100..200], A_逆クオリティ = new string('I', C_リード長) }).ToList();
            Assert.Empty(this.Get_足した配列([l_本体], l_対群, out var l_残った数));
            Assert.Equal(0L, l_残った数);
        }

        /// <summary>
        /// 200 塩基に届かない断片に乗るリードは、残りとみて組む
        /// </summary>
        [Fact]
        public void Get_残りの組み立て_短い断片に乗るリードは組む()
        {
            var l_分節 = Get_乱数配列(900, 79);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_分節)], this.Get_足した配列([Get_乱数配列(1_000, 80), l_分節[300..499]], Get_対群(l_分節, 10), out _).Select(UnitigBuilder.Get_正規向き));
        }

        /// <summary>
        /// クオリティの低い塩基をまたぐ k-mer は数えない
        /// </summary>
        [Fact]
        public void Get_残りの組み立て_クオリティの低い塩基は使わない()
        {
            var l_対群 = Get_対群(Get_乱数配列(900, 81), 10).Select(static x => x with { A_順クオリティ = new string('#', C_リード長), A_逆クオリティ = new string('#', C_リード長) }).ToList();
            Assert.Empty(this.Get_足した配列([Get_乱数配列(1_000, 82)], l_対群, out _));
        }

        /// <summary>
        /// 組めた配列の合計が出力の合計を超えたら、1 本も足さない
        /// </summary>
        /// <param name="p_出力の長さ">出力の配列の長さ</param>
        /// <param name="p_足す数">足す数</param>
        /// <param name="p_見送った長さ">見送った長さ</param>
        [Theory]
        [InlineData(1_400, 2, 0)]
        [InlineData(1_399, 0, 1_400)]
        public void Get_残りの組み立て_多すぎれば足さない(int p_出力の長さ, int p_足す数, int p_見送った長さ)
        {
            var l_結果 = LeftoverAssembler.Get_残りの組み立て([Get_乱数配列(p_出力の長さ, 85)], [.. Get_対群(Get_乱数配列(800, 86), 10), .. Get_対群(Get_乱数配列(600, 87), 10)], this._作業ディレクトリ, 2);
            Assert.Equal(p_足す数, l_結果.A_足す配列群.Count);
            Assert.Equal(p_見送った長さ, l_結果.A_見送った長さ);
        }

        /// <summary>
        /// 出力に 200 塩基以上の配列がなければ、何も足さない
        /// </summary>
        [Fact]
        public void Get_残りの組み立て_出力がなければ足さない()
        {
            Assert.Empty(this.Get_足した配列([], Get_対群(Get_乱数配列(900, 83), 10), out _));
        }

        /// <summary>
        /// 64 bit で詰めた k-mer は、本番の数え上げの詰め方 (RollingKmer) と同じ値になる
        /// </summary>
        [Fact]
        public void Get_kmer群_本番の詰め方と同じ()
        {
            var l_配列 = Get_乱数配列(300, 84);
            l_配列 = l_配列[..100] + "N" + l_配列[100..];
            var l_窓 = new RollingKmer(LeftoverAssembler.C_k長);
            List<ulong> l_正解 = [];
            foreach (var l_塩基 in l_配列)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_キー))
                {
                    l_正解.Add((ulong)l_キー.A_下位);
                }
            }

            Assert.Equal(l_正解, LeftoverAssembler.Get_kmer群(l_配列, null, 0));
            Assert.Equal(l_正解, LeftoverAssembler.Get_kmer群(l_配列.Replace('N', 'A'), new string('I', 100) + "#" + new string('I', 200), C_品質の下限));
        }

        /// <summary>
        /// 足した配列の見出しに印を書く
        /// </summary>
        [Fact]
        public void Get_見出し_残りから組んだ印()
        {
            Assert.Equal("7 length=4 topology=unknown leftover=true", AssemblyApplication.Get_見出し(7, new 形を決めた配列("ACGT", 配列の形.断片) { A_Is残りから組んだ = true }));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 残ったリードを組む
        /// </summary>
        /// <param name="p_出力群">出力の配列</param>
        /// <param name="p_対群">リードの対</param>
        /// <param name="p_残った数">残った対の数</param>
        /// <returns>足す配列</returns>
        private List<string> Get_足した配列(List<string> p_出力群, List<リードの対> p_対群, out long p_残った数)
        {
            var l_結果 = LeftoverAssembler.Get_残りの組み立て(p_出力群, p_対群, this._作業ディレクトリ, 2);
            p_残った数 = l_結果.A_残った数;
            return l_結果.A_足す配列群;
        }

        /// <summary>
        /// 配列を端から端まで覆う対を作る (どの所も 3 本以上のリードが覆うよう、端は繰り返す)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_間隔">リードの始まりの間隔</param>
        /// <returns>対</returns>
        private static List<リードの対> Get_対群(string p_配列, int p_間隔)
        {
            var l_最後 = p_配列.Length - C_リード長;
            var l_始まり群 = Enumerable.Range(0, (l_最後 / p_間隔) + 1).Select(x => x * p_間隔).Concat([0, 0, l_最後, l_最後, l_最後]);
            return [.. l_始まり群.Select(x => Get_対(p_配列.Substring(x, C_リード長), Util.V_逆相補(p_配列.Substring(Math.Min(l_最後, x + 50), C_リード長))))];
        }

        /// <summary>
        /// クオリティの高い対を作る
        /// </summary>
        /// <param name="p_順">リード 1</param>
        /// <param name="p_逆">リード 2</param>
        /// <returns>対</returns>
        private static リードの対 Get_対(string p_順, string p_逆)
        {
            return new リードの対(p_順, new string('I', p_順.Length), p_逆, new string('I', p_逆.Length), C_品質の下限);
        }

        /// <summary>
        /// 決まった種から塩基列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
