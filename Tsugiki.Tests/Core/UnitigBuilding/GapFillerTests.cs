using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// GapFiller (カットオフに届かない隙間を控えの k-mer で埋める) のテスト
    /// </summary>
    public class GapFillerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_fill_tests_";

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
        /// 隙間のリードの数 (カットオフより浅い)
        /// </summary>
        private const int C_浅い深さ = 5;

        /// <summary>
        /// カットオフ
        /// </summary>
        private const ulong C_カットオフ = 10UL;

        /// <summary>
        /// 隙間の始まり
        /// </summary>
        private const int C_始まり = 400;

        /// <summary>
        /// 隙間の終わり
        /// </summary>
        private const int C_終わり = 500;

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
        public GapFillerTests()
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
        /// 100 塩基の隙間を浅い k-mer で埋めると、正解の 1 本になる
        /// </summary>
        [Fact]
        public void Get_埋める道_浅い隙間を埋める()
        {
            var l_ゲノム = Get_乱数配列(900, 21);
            using var l_索引 = this.Get_索引(out var l_深さ計, [.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ),]);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.Equal(2, l_unitig群.Count);
            var l_道 = Assert.Single(GapFiller.Get_埋める道(l_unitig群, l_索引, l_深さ計));
            Assert.Equal(C_浅い深さ, l_道.A_最小の深さ);
            Assert.Contains(UnitigBuilder.Get_正規向き(l_道.A_道), new[] { UnitigBuilder.Get_正規向き(l_ゲノム[(C_始まり - C_k長)..(C_終わり + C_k長)]), });
            GapFiller.V_埋める(l_索引, [l_道]);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], UnitigBuilder.Get_unitig群(l_索引));
        }

        /// <summary>
        /// 元のリードで数えた深さが下限 (3) なら埋め、1 つ少なければ埋めない
        /// </summary>
        /// <param name="p_浅い深さ">隙間のリードの数</param>
        /// <param name="p_埋める数">埋める道の数</param>
        [Theory]
        [InlineData(3, 1)]
        [InlineData(2, 0)]
        public void Get_埋める道_深さの下限(int p_浅い深さ, int p_埋める数)
        {
            var l_ゲノム = Get_乱数配列(900, 22);
            Assert.Equal(p_埋める数, this.Get_埋めた数([.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, p_浅い深さ),]));
        }

        /// <summary>
        /// 浅い道が 2 つの別の相手に着くなら、どちらとも繋がない
        /// </summary>
        [Fact]
        public void Get_埋める道_相手が2つなら埋めない()
        {
            var l_ゲノム = Get_乱数配列(900, 23);
            var l_別の相手 = Get_乱数配列(400, 24);
            Assert.Equal(0, this.Get_埋めた数([.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ), (l_別の相手, C_深さ), (l_ゲノム[..450] + l_別の相手, C_浅い深さ),]));
        }

        /// <summary>
        /// 浅い道が別の unitig の途中に着くなら埋めない
        /// </summary>
        [Fact]
        public void Get_埋める道_別の配列の途中に着くなら埋めない()
        {
            var l_ゲノム = Get_乱数配列(900, 25);
            var l_別の配列 = Get_乱数配列(600, 26);
            Assert.Equal(0, this.Get_埋めた数([.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ), (l_別の配列, C_深さ), (l_ゲノム[..450] + l_別の配列[300..], C_浅い深さ),]));
        }

        /// <summary>
        /// 同じ unitig の両端は、浅い道があっても繋がない (環にしない)
        /// </summary>
        [Fact]
        public void Get_埋める道_同じ配列の両端は埋めない()
        {
            var l_配列 = Get_乱数配列(600, 27);
            Assert.Equal(0, this.Get_埋めた数([(l_配列, C_深さ), (l_配列[300..] + Get_乱数配列(80, 28) + l_配列[..300], C_浅い深さ),]));
        }

        /// <summary>
        /// 別の道が選んだ道の半分以下の深さなら深い方で埋め、半分より深ければ埋めない
        /// </summary>
        /// <param name="p_別の深さ">1 塩基違う別の道のリードの数 (選んだ道は 5)</param>
        /// <param name="p_埋める数">埋める道の数</param>
        [Theory]
        [InlineData(2, 1)]
        [InlineData(3, 0)]
        public void Get_埋める道_別の道の深さ(int p_別の深さ, int p_埋める数)
        {
            var l_ゲノム = Get_乱数配列(900, 29);
            var l_違い = l_ゲノム[..450] + (l_ゲノム[450] == 'A' ? 'C' : 'A') + l_ゲノム[451..];
            using var l_索引 = this.Get_索引(out var l_深さ計, [.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ), (l_違い, p_別の深さ),]);
            var l_道群 = GapFiller.Get_埋める道(UnitigBuilder.Get_unitig群(l_索引), l_索引, l_深さ計);
            Assert.Equal(p_埋める数, l_道群.Count);
            GapFiller.V_埋める(l_索引, l_道群);
            if (p_埋める数 > 0)
            {
                Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], UnitigBuilder.Get_unitig群(l_索引));
            }
        }

        /// <summary>
        /// 間に、両端とも行き止まりの短い小片があれば、それを通って埋める
        /// </summary>
        [Fact]
        public void Get_埋める道_小片を通って埋める()
        {
            var l_ゲノム = Get_乱数配列(900, 30);
            using var l_索引 = this.Get_索引(out var l_深さ計, [.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ), (l_ゲノム[430..470], C_深さ),]);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.Equal(3, l_unitig群.Count);
            GapFiller.V_埋める(l_索引, GapFiller.Get_埋める道(l_unitig群, l_索引, l_深さ計));
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], UnitigBuilder.Get_unitig群(l_索引));
        }

        /// <summary>
        /// 上限の長さの隙間は埋め、1 塩基長ければ埋めない
        /// </summary>
        /// <param name="p_長さ">隙間の長さ</param>
        /// <param name="p_埋める数">埋める道の数</param>
        [Theory]
        [InlineData(GapFiller.C_長さの上限, 1)]
        [InlineData(GapFiller.C_長さの上限 + 1, 0)]
        public void Get_埋める道_長さの上限(int p_長さ, int p_埋める数)
        {
            var l_ゲノム = Get_乱数配列(800 + p_長さ, 31);
            Assert.Equal(p_埋める数, this.Get_埋めた数([(l_ゲノム[..400], C_深さ), (l_ゲノム[(400 + p_長さ)..], C_深さ), (l_ゲノム, C_浅い深さ),]));
        }

        /// <summary>
        /// 控えがなければ何もしない
        /// </summary>
        [Fact]
        public void Get_埋める道_控えがなければ埋めない()
        {
            var l_ゲノム = Get_乱数配列(900, 32);
            using var l_索引 = this.Get_索引(out var l_深さ計, [.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ),]);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            l_索引.V_解放_控え();
            Assert.Empty(GapFiller.Get_埋める道(l_unitig群, l_索引, l_深さ計));
        }

        /// <summary>
        /// 相手の頭の塩基がプライマーの塩基のままで浅いリードと違うとき、アンプリコンで端から 35 塩基以内なら、頭を捨てて浅いリードの塩基で繋ぐ
        /// </summary>
        /// <param name="p_違う位置">相手の頭から数えた、違う塩基の位置</param>
        /// <param name="p_Isアンプリコン">アンプリコンか</param>
        /// <param name="p_埋める数">埋める道の数</param>
        [Theory]
        [InlineData(0, true, 1)]
        [InlineData(34, true, 1)]
        [InlineData(35, true, 0)]
        [InlineData(0, false, 0)]
        public void Get_埋める道_相手の頭がプライマーの塩基(int p_違う位置, bool p_Isアンプリコン, int p_埋める数)
        {
            var l_ゲノム = Get_乱数配列(900, 34);
            var l_位置 = C_終わり + p_違う位置;
            var l_プライマーの塩基 = l_ゲノム[l_位置] == 'A' ? 'C' : 'A';
            var l_相手 = l_ゲノム[C_終わり..l_位置] + l_プライマーの塩基 + l_ゲノム[(l_位置 + 1)..];
            using var l_索引 = this.Get_索引(out var l_深さ計, [(l_ゲノム[..C_始まり], C_深さ), (l_相手, C_深さ), (l_ゲノム[..700], C_浅い深さ),], p_k長: 41);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.Equal(2, l_unitig群.Count);
            var l_道群 = GapFiller.Get_埋める道(l_unitig群, l_索引, l_深さ計, p_Isアンプリコン);
            Assert.Equal(p_埋める数, l_道群.Count);
            if (p_埋める数 > 0)
            {
                GapFiller.V_埋める(l_索引, l_道群);
                Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], UnitigBuilder.Get_unitig群(l_索引));
            }
        }

        /// <summary>
        /// 相手の頭を読むリードが外向きに読み終わるもの (プライマーで始まるリードではない) なら、頭は試料の塩基なので捨てない
        /// </summary>
        /// <param name="p_内向きの数">頭から内向きに読むリードの数 (外向きと合わせて 20)</param>
        /// <param name="p_埋める数">埋める道の数</param>
        [Theory]
        [InlineData(10, 1)]
        [InlineData(9, 0)]
        public void Get_埋める道_頭を外向きに読むリードが多いなら捨てない(int p_内向きの数, int p_埋める数)
        {
            var l_ゲノム = Get_乱数配列(900, 35);
            var l_相手 = (l_ゲノム[C_終わり] == 'A' ? 'C' : 'A') + l_ゲノム[(C_終わり + 1)..];
            using var l_索引 = this.Get_索引(out var l_深さ計, [(l_ゲノム[..C_始まり], C_深さ), (l_相手, p_内向きの数), (Util.V_逆相補(l_相手), C_深さ - p_内向きの数), (l_ゲノム[..700], C_浅い深さ),], p_k長: 41);
            Assert.Equal(p_埋める数, GapFiller.Get_埋める道(UnitigBuilder.Get_unitig群(l_索引), l_索引, l_深さ計, p_Isアンプリコン: true).Count);
        }

        /// <summary>
        /// 途中で分かれる行き止まりの枝が、選んだ道の写し (1 塩基違い) で道より深ければ埋めない。同じ深さまでか、似ていない枝なら埋める
        /// </summary>
        /// <param name="p_枝の深さ">行き止まりの枝のリードの数 (選んだ道は 5)</param>
        /// <param name="p_Is写し">枝が選んだ道の写しか (偽なら無関係の配列へ飛ぶ)</param>
        /// <param name="p_Is逆向き">右端の側から分かれる枝か</param>
        /// <param name="p_埋める数">埋める道の数</param>
        [Theory]
        [InlineData(5, true, false, 1)]
        [InlineData(6, true, false, 0)]
        [InlineData(6, true, true, 0)]
        [InlineData(9, false, false, 1)]
        [InlineData(9, false, true, 1)]
        public void Get_埋める道_深い行き止まりの枝(int p_枝の深さ, bool p_Is写し, bool p_Is逆向き, int p_埋める数)
        {
            var l_ゲノム = Get_乱数配列(900, 36);
            if (p_Is逆向き)
            {
                l_ゲノム = Util.V_逆相補(l_ゲノム);
            }

            var l_違う塩基 = l_ゲノム[460] == 'A' ? 'C' : 'A';
            var l_枝 = l_ゲノム[420..460] + l_違う塩基 + (p_Is写し ? l_ゲノム[461..485] : Get_乱数配列(24, 37));
            if (p_Is逆向き)
            {
                (l_ゲノム, l_枝) = (Util.V_逆相補(l_ゲノム), Util.V_逆相補(l_枝));
            }

            Assert.Equal(p_埋める数, this.Get_埋めた数([.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム, C_浅い深さ), (l_枝, p_枝の深さ),]));
        }

        /// <summary>
        /// 浅いリードが片側で相手と k-1 塩基より短くしか重ならないとき、30 塩基以上 (k=41) 重なれば延ばして繋ぎ、足りなければ索引を元に戻す
        /// </summary>
        /// <param name="p_重なり">浅いリードと相手の重なり</param>
        /// <param name="p_繋がる数">繋がる延びの数</param>
        [Theory]
        [InlineData(35, 1)]
        [InlineData(25, 0)]
        public void V_延ばして繋ぐ_短い重なり(int p_重なり, int p_繋がる数)
        {
            var l_ゲノム = Get_乱数配列(900, 33);
            using var l_索引 = this.Get_索引(out var l_深さ計, [.. Get_隙間のあるリード(l_ゲノム), (l_ゲノム[300..(C_終わり + p_重なり)], C_浅い深さ),], p_k長: 41);
            var l_前 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.Equal(2, l_前.Count);
            Assert.Empty(GapFiller.Get_埋める道(l_前, l_索引, l_深さ計));
            Assert.Equal(p_繋がる数, GapFiller.V_延ばして繋ぐ(l_前, l_索引, l_深さ計).Count);
            Assert.Equal(p_繋がる数 > 0 ? [UnitigBuilder.Get_正規向き(l_ゲノム)] : l_前, UnitigBuilder.Get_unitig群(l_索引));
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
        /// 隙間の前と後の、深いリード
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <returns>リードと数</returns>
        private static (string A_リード, int A_数)[] Get_隙間のあるリード(string p_ゲノム)
        {
            return [(p_ゲノム[..C_始まり], C_深さ), (p_ゲノム[C_終わり..], C_深さ),];
        }

        /// <summary>
        /// リードから索引を作り、埋める道の数を返す
        /// </summary>
        /// <param name="p_リード群">リードと数</param>
        /// <returns>埋める道の数</returns>
        private int Get_埋めた数((string A_リード, int A_数)[] p_リード群)
        {
            using var l_索引 = this.Get_索引(out var l_深さ計, p_リード群);
            return GapFiller.Get_埋める道(UnitigBuilder.Get_unitig群(l_索引), l_索引, l_深さ計).Count;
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
