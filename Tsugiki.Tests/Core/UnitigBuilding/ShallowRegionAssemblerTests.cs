using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// ShallowRegionAssembler (カットオフに届かない浅い所を別に組んで足す) のテスト
    /// </summary>
    public class ShallowRegionAssemblerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_shallow_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 31;

        /// <summary>
        /// 本体のリードの数 (カットオフより深い)
        /// </summary>
        private const int C_深さ = 20;

        /// <summary>
        /// 浅い所のリードの数 (カットオフより浅い)
        /// </summary>
        private const int C_浅い深さ = 5;

        /// <summary>
        /// カットオフ
        /// </summary>
        private const ulong C_カットオフ = 10UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 一時ディレクトリを作る
        /// </summary>
        public ShallowRegionAssemblerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_作業ディレクトリ + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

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
        /// 本体の端から続く浅い配列は、1 本に延びる
        /// </summary>
        [Fact]
        public void V_足す_浅い延びを足す()
        {
            var l_ゲノム = Get_乱数配列(900, 41);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], this.Get_足した後([(l_ゲノム[..500], C_深さ), (l_ゲノム, C_浅い深さ),], [], out var l_足した数));
            Assert.Equal(1, l_足した数);
        }

        /// <summary>
        /// 深さが 1 割に届かないほど急に落ちる端の先 (分子の本当の端に付いたキメラなど) と、下限 (100 個) に届かない短い延びは足さない
        /// </summary>
        /// <param name="p_本体の深さ">本体のリードの数</param>
        /// <param name="p_延びの長さ">本体の端から先の塩基数</param>
        /// <param name="p_足す数">足す配列の数</param>
        [Theory]
        [InlineData(40, 300, 1)]
        [InlineData(60, 300, 0)]
        [InlineData(20, 100, 1)]
        [InlineData(20, 99, 0)]
        public void V_足す_延びの条件(int p_本体の深さ, int p_延びの長さ, int p_足す数)
        {
            var l_ゲノム = Get_乱数配列(500 + p_延びの長さ, 42);
            _ = this.Get_足した後([(l_ゲノム[..500], p_本体の深さ), (l_ゲノム, C_浅い深さ),], [], out var l_足した数);
            Assert.Equal(p_足す数, l_足した数);
        }

        /// <summary>
        /// 1,000 塩基より長い浅い所の両側の本体を 1 本に繋ぐ
        /// </summary>
        [Fact]
        public void V_足す_長い浅い所で繋ぐ()
        {
            var l_ゲノム = Get_乱数配列(2_400, 43);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], this.Get_足した後([(l_ゲノム[..500], C_深さ), (l_ゲノム[1_900..], C_深さ), (l_ゲノム, C_浅い深さ),], [], out var l_足した数));
            Assert.Equal(1, l_足した数);
        }

        /// <summary>
        /// 同じ配列の両端は、浅い配列があっても繋がない (環にしない)
        /// </summary>
        [Fact]
        public void V_足す_同じ配列の両端は繋がない()
        {
            var l_ゲノム = Get_乱数配列(600, 44);
            var l_間 = Get_乱数配列(200, 45);
            _ = this.Get_足した後([(l_ゲノム, C_深さ), (l_ゲノム[^200..] + l_間 + l_ゲノム[..200], C_浅い深さ),], [], out var l_足した数);
            Assert.Equal(0, l_足した数);
        }

        /// <summary>
        /// 本体に触れない浅い配列は、本体と結ぶリード対が 2 組以上あるときだけ足す
        /// </summary>
        /// <param name="p_対の数">本体と離れ島を結ぶリード対の数</param>
        /// <param name="p_足す数">足す配列の数</param>
        [Theory]
        [InlineData(2, 1)]
        [InlineData(1, 0)]
        public void V_足す_離れ島はリード対で選ぶ(int p_対の数, int p_足す数)
        {
            var l_本体 = Get_乱数配列(600, 46);
            var l_離れ島 = Get_乱数配列(300, 47);
            _ = this.Get_足した後([(l_本体, C_深さ), (l_離れ島, C_浅い深さ),], [.. Enumerable.Repeat((l_本体[400..500], Util.V_逆相補(l_離れ島[50..150])), p_対の数),], out var l_足した数);
            Assert.Equal(p_足す数, l_足した数);
        }

        /// <summary>
        /// 足した離れ島とだけリード対で結ばれる離れ島も足す
        /// </summary>
        [Fact]
        public void V_足す_離れ島の先の離れ島()
        {
            var l_本体 = Get_乱数配列(600, 48);
            var (l_島1, l_島2) = (Get_乱数配列(300, 49), Get_乱数配列(300, 50));
            var l_後 = this.Get_足した後([(l_本体, C_深さ), (l_島1, C_浅い深さ), (l_島2, C_浅い深さ),], [.. Enumerable.Repeat((l_本体[400..500], Util.V_逆相補(l_島1[50..150])), 3), .. Enumerable.Repeat((l_島1[150..250], Util.V_逆相補(l_島2[50..150])), 3),], out var l_足した数);
            Assert.Equal(2, l_足した数);
            Assert.Equal(3, l_後.Count);
        }

        /// <summary>
        /// 本体と少しだけ違う浅い配列 (少数派の株) は、リード対で結ばれても足さない
        /// </summary>
        [Fact]
        public void V_足す_本体の写しは足さない()
        {
            var l_本体 = Get_乱数配列(900, 51);
            var l_写し = l_本体[300..700].ToCharArray();
            for (var l_位置 = 10; l_位置 < l_写し.Length; l_位置 += 50)
            {
                l_写し[l_位置] = l_写し[l_位置] == 'A' ? 'C' : 'A';
            }

            _ = this.Get_足した後([(l_本体, C_深さ), (new string(l_写し), C_浅い深さ),], [.. Enumerable.Repeat((l_本体[100..200], Util.V_逆相補(new string(l_写し)[50..150])), 5),], out var l_足した数);
            Assert.Equal(0, l_足した数);
        }

        /// <summary>
        /// 離れ島から外へ出る対のうち、本体に着くものが半分に届かなければ足さない (宿主の配列が、くっついた断片の対で結ばれて見えるだけ)
        /// </summary>
        /// <param name="p_ほかの対の数">本体のほかの所へ出る対の数 (本体に着く対は 3)</param>
        /// <param name="p_足す数">足す配列の数</param>
        [Theory]
        [InlineData(3, 1)]
        [InlineData(4, 0)]
        public void V_足す_大半の対がほかへ出る離れ島は足さない(int p_ほかの対の数, int p_足す数)
        {
            var l_本体 = Get_乱数配列(600, 55);
            var l_離れ島 = Get_乱数配列(300, 56);
            _ = this.Get_足した後([(l_本体, C_深さ), (l_離れ島, C_浅い深さ),], [.. Enumerable.Repeat((l_本体[400..500], Util.V_逆相補(l_離れ島[50..150])), 3), .. Enumerable.Repeat((Get_乱数配列(100, 59), l_離れ島[50..150]), p_ほかの対の数),], out var l_足した数);
            Assert.Equal(p_足す数, l_足した数);
        }

        /// <summary>
        /// 最も大きい配列の 0.01 倍に届かない深さの配列 (宿主らしいもの) は延ばさない
        /// </summary>
        /// <param name="p_大きい配列の深さ">最も大きい配列のリードの数 (浅い配列は 15)</param>
        /// <param name="p_足す数">足す配列の数</param>
        [Theory]
        [InlineData(1_500, 1)]
        [InlineData(1_501, 0)]
        public void V_足す_極端に浅い配列は延ばさない(int p_大きい配列の深さ, int p_足す数)
        {
            var l_浅い配列 = Get_乱数配列(800, 60);
            _ = this.Get_足した後([(Get_乱数配列(600, 61), p_大きい配列の深さ), (l_浅い配列[..500], 10), (l_浅い配列, C_浅い深さ),], [], out var l_足した数);
            Assert.Equal(p_足す数, l_足した数);
        }

        /// <summary>
        /// 初めからある小片が 100 個に満たない k-mer だけ延びる離れ島は、リード対があっても足さない
        /// </summary>
        /// <param name="p_延びの長さ">小片の端から先の塩基数</param>
        /// <param name="p_足す数">足す配列の数</param>
        [Theory]
        [InlineData(100, 1)]
        [InlineData(99, 0)]
        public void V_足す_小片が少し延びるだけの離れ島は足さない(int p_延びの長さ, int p_足す数)
        {
            var l_本体 = Get_乱数配列(600, 62);
            var l_小片 = Get_乱数配列(300 + p_延びの長さ, 63);
            _ = this.Get_足した後([(l_本体, C_深さ), (l_小片[..300], C_深さ), (l_小片, C_浅い深さ),], [.. Enumerable.Repeat((l_本体[400..500], Util.V_逆相補(l_小片[50..150])), 5),], out var l_足した数);
            Assert.Equal(p_足す数, l_足した数);
        }

        /// <summary>
        /// 500 塩基に満たない配列 (宿主の浅い小片など) は、それだけでは延ばさない
        /// </summary>
        [Fact]
        public void V_足す_短い小片は延ばさない()
        {
            var l_小片 = Get_乱数配列(700, 57);
            _ = this.Get_足した後([(Get_乱数配列(600, 58), C_深さ), (l_小片[..400], C_深さ), (l_小片, C_浅い深さ),], [], out var l_足した数);
            Assert.Equal(0, l_足した数);
        }

        /// <summary>
        /// 本体の途中から分かれる浅い配列 (読み誤りの枝やキメラ) は足さず、本体を切らない
        /// </summary>
        [Fact]
        public void V_足す_本体の途中から分かれる配列は足さない()
        {
            var l_本体 = Get_乱数配列(900, 52);
            var l_後 = this.Get_足した後([(l_本体, C_深さ), (l_本体[300..450] + Get_乱数配列(300, 53), C_浅い深さ),], [], out var l_足した数);
            Assert.Equal(0, l_足した数);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_本体)], l_後);
        }

        /// <summary>
        /// 浅い所の途中の、半分以下の深さの短い枝は外して延ばす
        /// </summary>
        [Fact]
        public void V_足す_浅い所の枝を外して延ばす()
        {
            var l_ゲノム = Get_乱数配列(900, 54);
            var l_枝 = l_ゲノム[650..700] + (l_ゲノム[700] == 'A' ? 'C' : 'A') + l_ゲノム[701..720];
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], this.Get_足した後([(l_ゲノム[..500], C_深さ), (l_ゲノム, 8), (l_枝, 4),], [], out _));
        }

        /// <summary>
        /// 直前の深さの 1 割に届かない所で止まる
        /// </summary>
        [Fact]
        public void Get_続く数_急に落ちる所で止まる()
        {
            Assert.Equal(3, ShallowRegionAssembler.Get_続く数([100D, 100D, 100D], [50D, 20D, 10D, 9D, 50D]));
            Assert.Equal(2, ShallowRegionAssembler.Get_続く数([], [5D, 5D]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// リードから索引を作り、浅い所を足した後の unitig 群を返す
        /// </summary>
        /// <param name="p_リード群">k-mer を数えるリードと数</param>
        /// <param name="p_対群">離れ島を結ぶリード対</param>
        /// <param name="p_足した数">足した配列の数</param>
        /// <returns>unitig 群</returns>
        private List<string> Get_足した後((string A_リード, int A_数)[] p_リード群, (string A_順, string A_逆)[] p_対群, out int p_足した数)
        {
            var (l_順, l_逆) = (Path.Combine(this._作業ディレクトリ, "r1.fastq"), Path.Combine(this._作業ディレクトリ, "r2.fastq"));
            V_書く(l_順, p_対群.Select(static x => x.A_順));
            V_書く(l_逆, p_対群.Select(static x => x.A_逆));
            using var l_索引 = this.Get_索引(out var l_深さ計, p_リード群);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            p_足した数 = ShallowRegionAssembler.V_足す(ref l_unitig群, l_索引, l_深さ計, p_対群.Length > 0 ? [(l_順, l_逆)] : null).Count;
            return l_unitig群;
        }

        /// <summary>
        /// リードを FASTQ に書く
        /// </summary>
        /// <param name="p_パス">書く先</param>
        /// <param name="p_リード群">リード</param>
        private static void V_書く(string p_パス, IEnumerable<string> p_リード群)
        {
            File.WriteAllLines(p_パス, p_リード群.SelectMany(static (x, i) => new[] { $"@{i}", x, "+", new string('I', x.Length), }));
        }

        /// <summary>
        /// リードの k-mer を数えた索引 (カットオフ未満は控える) と、同じリードのファイルで数える深さ計を作る
        /// </summary>
        /// <param name="p_深さ計">深さ計</param>
        /// <param name="p_リード群">リードと数</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex Get_索引(out OriginalDepthMeter p_深さ計, (string A_リード, int A_数)[] p_リード群, int p_k長 = C_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            var l_索引 = new TrustedKmerIndex(l_作業, p_k長);
            List<string> l_行群 = [];
            foreach (var (l_リード, l_数) in p_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_リード);
                for (var l_回 = 0; l_回 < l_数; l_回++)
                {
                    l_行群.AddRange([$"@{l_行群.Count}", l_リード, "+", new string('I', l_リード.Length),]);
                    for (var l_位置 = 0; l_位置 + p_k長 <= l_塩基列.Length; l_位置++)
                    {
                        l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                    }
                }
            }

            var l_パス = Path.Combine(l_作業, "reads.fastq");
            File.WriteAllLines(l_パス, l_行群);
            l_索引.V_適用_カットオフ(C_カットオフ, MinorPathRescuer.C_控えの下限);
            p_深さ計 = new OriginalDepthMeter(l_索引, [l_パス]);
            return l_索引;
        }

        #endregion
    }
}
