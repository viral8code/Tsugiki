using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// BubblePopper (読み誤りとみられる泡の浅い側の消去) と、元のリードで深さを数え直す OriginalDepthMeter のテスト
    /// </summary>
    public class BubblePopperTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_bubble_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 本道の k-mer の出現回数
        /// </summary>
        private const int C_本道の深さ = 20;

        /// <summary>
        /// 少数派の違いを試すときの、本道の k-mer の出現回数
        /// </summary>
        private const int C_深い本道の深さ = 100;

        /// <summary>
        /// 泡を作る位置
        /// </summary>
        private const int C_泡の位置 = 300;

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
        public BubblePopperTests()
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
        /// ホモポリマーが 1 塩基短く読まれた浅い道は消え、本道が 1 本につながる
        /// </summary>
        [Fact]
        public void ホモポリマーの長さ違いの浅い道を消す()
        {
            var l_ゲノム = Get_ホモポリマー入り(41, 8);
            var l_短い = l_ゲノム.Remove(C_泡の位置, 1);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_短い[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 8));
            Assert.True(UnitigBuilder.Get_unitig群(l_索引).Count > 1);
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), out var l_泡);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
            Assert.Equal(泡の種類.ホモポリマー, Assert.Single(l_泡).A_種類);
        }

        /// <summary>
        /// 1 塩基の置換で、本物の違いとみるには浅すぎても、浅い側が深い側の 2 割を超える泡は消さずに泡のまま残す (印は付けない)
        /// </summary>
        [Fact]
        public void 置換の泡は浅い側が2割を超えれば残す()
        {
            var l_ゲノム = Get_乱数配列(600, 42);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 6));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out var l_泡, out var l_変異群, out _);
            Assert.True(l_結果.Count > 1);
            Assert.Empty(l_泡);
            Assert.Empty(l_変異群);
        }

        /// <summary>
        /// 両鎖に出る 15% ほどの置換は、多数側を通しで 1 本にし、少数側を消さずに別に残す
        /// </summary>
        [Fact]
        public void 少数派の置換は多数側を通して別に残す()
        {
            var l_ゲノム = Get_乱数配列(600, 46);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_深い本道の深さ), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 18));
            Assert.True(UnitigBuilder.Get_unitig群(l_索引).Count > 1);
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out var l_泡, out var l_変異群, out _);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
            Assert.Empty(l_泡);
            var l_少数 = Assert.Single(l_変異群);
            Assert.True(l_少数.A_Is通した);
            Assert.Equal(泡の種類.置換, l_少数.A_種類);
            Assert.Equal(18D / 118D, l_少数.A_割合, 3);
            Assert.True(l_変異.Contains(l_少数.A_少数側の道, StringComparison.Ordinal) || l_変異.Contains(Util.V_逆相補(l_少数.A_少数側の道), StringComparison.Ordinal));
        }

        /// <summary>
        /// 少数側が C_通す割合の上限 を超える泡は、多数側を通さずに切ったまま残す
        /// </summary>
        [Fact]
        public void 少数側の多い泡は切ったまま残す()
        {
            var l_ゲノム = Get_乱数配列(600, 47);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_深い本道の深さ), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 43));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out _, out var l_変異群, out _);
            Assert.True(l_結果.Count > 1);
            Assert.False(Assert.Single(l_変異群).A_Is通した);
        }

        /// <summary>
        /// 切る書き方では、通せる泡も切ったまま残す
        /// </summary>
        [Fact]
        public void 切る書き方ではどの泡も通さない()
        {
            var l_ゲノム = Get_乱数配列(600, 46);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_深い本道の深さ), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 18));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: false, out var l_泡, out var l_変異群, out _);
            Assert.True(l_結果.Count > 1);
            Assert.Empty(l_泡);
            Assert.False(Assert.Single(l_変異群).A_Is通した);
        }

        /// <summary>
        /// 繋がった成分ごとの少数側の割合の合計が上限を超えないよう、割合の小さい泡から通す
        /// </summary>
        [Fact]
        public void 成分ごとの割合の合計で通す泡を絞る()
        {
            var l_ゲノム = Get_乱数配列(700, 48);
            var l_配列群 = new List<(string, int)> { (l_ゲノム, C_深い本道の深さ) };
            foreach (var (l_位置, l_回数) in new[] { (150, 25), (350, 24), (550, 23), })
            {
                l_配列群.Add((Get_置換(l_ゲノム, l_位置)[(l_位置 - 40)..(l_位置 + 40)], l_回数));
            }

            using var l_索引 = this.Get_索引([.. l_配列群]);
            _ = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out _, out var l_変異群, out _);
            Assert.Equal(3, l_変異群.Count);
            Assert.Equal(2, l_変異群.Count(static x => x.A_Is通した));
            // 割合の最も大きい泡 (25 回) が切ったまま残る
            Assert.Equal(25D, l_変異群.Single(static x => !x.A_Is通した).A_少数側の深さ);
            Assert.True(l_変異群.Where(static x => x.A_Is通した).Sum(static x => x.A_割合) <= TipClipper.C_通す割合の合計の上限);
        }

        /// <summary>
        /// 少数側の割合が C_変異の最小割合 に届かない置換は、深くても読み誤りとして潰す
        /// </summary>
        [Fact]
        public void 割合の小さすぎる置換は潰す()
        {
            var l_ゲノム = Get_乱数配列(600, 49);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, 500), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 10));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out var l_泡, out var l_変異群, out _);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
            Assert.Single(l_泡);
            Assert.Empty(l_変異群);
        }

        /// <summary>
        /// 本物の違いとみるのは、両鎖に深い側と同じくらいの割合で出るものだけ (割合のずれる違いは、片鎖に偏れば潰し、そうでなければ泡のまま残す)
        /// </summary>
        [Fact]
        public void 鎖の割合が深い側と違えば読み誤りとみる()
        {
            var l_深い = new 鎖ごとの深さ(2000, 1000, 1000);
            Assert.Equal(泡の判定.変異, BubblePopper.Get_判定("AAAA", "AACA", 泡の種類.置換, l_深い, new 鎖ごとの深さ(400, 200, 200)));
            Assert.Equal(泡の判定.変異, BubblePopper.Get_判定("AAAA", "AACA", 泡の種類.置換, l_深い, new 鎖ごとの深さ(430, 310, 120)));
            Assert.Equal(泡の判定.不明, BubblePopper.Get_判定("AAAA", "AACA", 泡の種類.置換, l_深い, new 鎖ごとの深さ(500, 390, 110)));
            Assert.Equal(泡の判定.誤り, BubblePopper.Get_判定("AAAA", "AACA", 泡の種類.置換, l_深い, new 鎖ごとの深さ(400, 400, 0)));
        }

        /// <summary>
        /// 6 から 9 塩基のホモポリマーの長さ違いは 1 割以上なら本物の違い、それ以外の違いは読み誤りとしては潰さない
        /// </summary>
        [Fact]
        public void 短いホモポリマーとその他の違いの判定()
        {
            var l_長い8 = "AT" + new string('C', 8) + "GA";
            var l_長い7 = "AT" + new string('C', 7) + "GA";
            var l_深い = new 鎖ごとの深さ(100, null, null);
            Assert.Equal(泡の判定.変異, BubblePopper.Get_判定(l_長い8, l_長い7, 泡の種類.ホモポリマー, l_深い, new 鎖ごとの深さ(25, null, null)));
            Assert.Equal(泡の判定.誤り, BubblePopper.Get_判定(l_長い8, l_長い7, 泡の種類.ホモポリマー, l_深い, new 鎖ごとの深さ(10, null, null)));
            Assert.Equal(泡の判定.不明, BubblePopper.Get_判定("AAAA", "ACCA", 泡の種類.その他, l_深い, new 鎖ごとの深さ(2, null, null)));
            Assert.Equal(泡の判定.変異, BubblePopper.Get_判定("AAAA", "ACCA", 泡の種類.その他, l_深い, new 鎖ごとの深さ(20, null, null)));
        }

        /// <summary>
        /// 通した泡の少数側は親を指す別の配列として後ろに書き、切ったまま残した泡は両方の枝に印を付ける
        /// </summary>
        [Fact]
        public void 少数側を親を指す配列として足す()
        {
            var l_親 = Get_乱数配列(400, 50);
            var l_多数 = l_親[100..141];
            var l_少数 = Get_置換(l_多数, 20);
            var l_枝1 = Get_乱数配列(41, 51);
            var l_枝2 = Get_置換(l_枝1, 20);
            List<形を決めた配列> l_配列群 = [new 形を決めた配列(l_親, 配列の形.線状), new 形を決めた配列(l_枝1, 配列の形.断片), new 形を決めた配列(l_枝2, 配列の形.断片)];
            // 親は逆向きの道で探しても見つかり、少数側は親の向きに揃える
            List<変異の泡> l_変異 = [new 変異の泡(Util.V_逆相補(l_多数), Util.V_逆相補(l_少数), 泡の種類.置換, 85, 15, A_Is通した: true), new 変異の泡(l_枝1, l_枝2, 泡の種類.置換, 60, 40, A_Is通した: false)];
            var l_結果 = AssemblyApplication.Get_少数側を足した配列群(l_配列群, l_変異, C_k長);
            Assert.Equal(4, l_結果.Count);
            Assert.Equal(1, l_結果[0].A_少数側の数);
            Assert.Equal(l_少数, l_結果[3].A_配列);
            var l_見出し = AssemblyApplication.Get_見出し(4, l_結果[3]);
            Assert.Contains(" variant=minor variant_of=1 variant_at=121 variant_fraction=0.150 variant_type=substitution", l_見出し, StringComparison.Ordinal);
            Assert.Contains(" variants=1", AssemblyApplication.Get_見出し(1, l_結果[0]), StringComparison.Ordinal);
            Assert.Contains(" variant=branch variant_fraction=0.600 bubble=1", AssemblyApplication.Get_見出し(2, l_結果[1]), StringComparison.Ordinal);
            Assert.Contains(" variant=branch variant_fraction=0.400 bubble=1", AssemblyApplication.Get_見出し(3, l_結果[2]), StringComparison.Ordinal);
        }

        /// <summary>
        /// 1 塩基の置換で、浅い側が深い側の 2 割以下の泡は潰す
        /// </summary>
        [Fact]
        public void 置換の泡は浅ければ潰す()
        {
            var l_ゲノム = Get_乱数配列(600, 43);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 3));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), out var l_泡);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
            Assert.Equal(泡の種類.置換, Assert.Single(l_泡).A_種類);
        }

        /// <summary>
        /// 片方の鎖のリードにだけ出る違いは、2 割を超えていても読み誤りとして潰す
        /// </summary>
        [Fact]
        public void 片方の鎖にだけ出る置換は潰す()
        {
            var l_深い = new 鎖ごとの深さ(40, 20, 20);
            var l_浅い = new 鎖ごとの深さ(15, 15, 0);
            Assert.NotNull(BubblePopper.Get_潰す泡("AAAA", "AACA", 泡の種類.置換, l_深い, l_浅い));
            Assert.Null(BubblePopper.Get_潰す泡("AAAA", "AACA", 泡の種類.置換, l_深い, new 鎖ごとの深さ(15, 8, 7)));
            Assert.Null(BubblePopper.Get_潰す泡("AAAA", "AACA", 泡の種類.置換, l_深い, new 鎖ごとの深さ(15, null, null)));
        }

        /// <summary>
        /// 長いホモポリマーでは、浅い側が深い側の 8 割まで潰す (短い連続では 5 割まで)
        /// </summary>
        [Fact]
        public void 長いホモポリマーでは比を緩める()
        {
            var l_長い11 = "AT" + new string('C', 11) + "GA";
            var l_長い10 = "AT" + new string('C', 10) + "GA";
            Assert.Equal(11, BubblePopper.Get_ホモポリマーの長さ(l_長い11, l_長い10));
            Assert.NotNull(BubblePopper.Get_潰す泡(l_長い11, l_長い10, 泡の種類.ホモポリマー, new 鎖ごとの深さ(189, null, null), new 鎖ごとの深さ(100, null, null)));
            var l_短い7 = "AT" + new string('C', 7) + "GA";
            var l_短い6 = "AT" + new string('C', 6) + "GA";
            Assert.Null(BubblePopper.Get_潰す泡(l_短い7, l_短い6, 泡の種類.ホモポリマー, new 鎖ごとの深さ(189, null, null), new 鎖ごとの深さ(100, null, null)));
        }

        /// <summary>
        /// ホモポリマーの長さ違いと見なすのは、1 塩基の挿入か欠失で一致し、その連続が十分長いときだけ
        /// </summary>
        [Fact]
        public void ホモポリマーのずれを見分ける()
        {
            Assert.True(BubblePopper.Isホモポリマーのずれ("ATGGGGGGCA", "ATGGGGGCA"));
            Assert.False(BubblePopper.Isホモポリマーのずれ("ATGGGCA", "ATGGCA"));
            Assert.False(BubblePopper.Isホモポリマーのずれ("ATGGGGGGCA", "ATGGGGGTCA"));
            Assert.Equal(0, BubblePopper.Get_ホモポリマーの長さ("ATCGATCG", "ATCATCGA"));
        }

        /// <summary>
        /// 元のリードで数え直すと、間引いた索引ではなくリードの出現回数を鎖ごとに数える
        /// </summary>
        [Fact]
        public void 元のリードで鎖ごとに数える()
        {
            var l_ゲノム = Get_乱数配列(200, 44);
            var l_部分 = l_ゲノム[50..150];
            var l_パス = Path.Combine(this._作業ディレクトリ, "reads.fastq");
            var l_行 = new List<string>();
            for (var l_回 = 0; l_回 < 7; l_回++)
            {
                l_行.AddRange(["@r", l_部分, "+", new string('I', l_部分.Length)]);
            }

            for (var l_回 = 0; l_回 < 3; l_回++)
            {
                var l_逆 = Util.V_逆相補(l_部分);
                l_行.AddRange(["@q", l_逆, "+", new string('I', l_逆.Length)]);
            }

            File.WriteAllLines(l_パス, l_行);
            using var l_索引 = this.Get_索引((l_ゲノム, 2));
            var l_深さ = Assert.Single(new OriginalDepthMeter(l_索引, [l_パス]).Get_深さ群([l_ゲノム[60..120]]));
            Assert.Equal(10D, l_深さ.A_合計);
            Assert.Equal(7D, l_深さ.A_順鎖);
            Assert.Equal(3D, l_深さ.A_逆鎖);
        }

        /// <summary>
        /// 潰した泡は見出しに数で残り、環では継ぎ目を跨ぐ泡も数える
        /// </summary>
        [Fact]
        public void 潰した泡を見出しに数える()
        {
            var l_本体 = Get_乱数配列(300, 45);
            var l_継ぎ目を跨ぐ = l_本体[^30..] + l_本体[..30];
            var l_泡 = new 潰した泡(l_継ぎ目を跨ぐ, "A", 泡の種類.置換, 20, 2);
            var l_環 = new 形を決めた配列(l_本体, 配列の形.環状);
            Assert.Equal(1, AssemblyApplication.Get_含む数(l_環, new PathLocator([l_泡.A_残した道]), C_k長));
            Assert.Equal(0, AssemblyApplication.Get_含む数(l_環 with { A_形 = 配列の形.断片 }, new PathLocator([l_泡.A_残した道]), C_k長));
            Assert.Contains(" collapsed_bubbles=1", AssemblyApplication.Get_見出し(1, l_環 with { A_潰した泡数 = 1 }), StringComparison.Ordinal);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// C_泡の位置 からホモポリマーを置いた配列を作る
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <param name="p_長さ">ホモポリマーの長さ</param>
        /// <returns>配列</returns>
        private static string Get_ホモポリマー入り(int p_種, int p_長さ)
        {
            var l_前 = Get_乱数配列(C_泡の位置, p_種).TrimEnd('C');
            l_前 = l_前.PadRight(C_泡の位置, 'A');
            return l_前 + new string('C', p_長さ) + "G" + Get_乱数配列(300, p_種 + 100);
        }

        /// <summary>
        /// 位置の 1 塩基を別の塩基に置き換える
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">位置</param>
        /// <returns>置き換えた配列</returns>
        private static string Get_置換(string p_配列, int p_位置)
        {
            return p_配列[..p_位置] + Consts.塩基文字.First(x => x != p_配列[p_位置]) + p_配列[(p_位置 + 1)..];
        }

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
        /// 配列ごとに決めた回数だけ k-mer を数えた索引を作る (カットオフ 2)
        /// </summary>
        /// <param name="p_配列群">配列と、その k-mer を数える回数</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex Get_索引(params (string A_配列, int A_回数)[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            var l_索引 = new TrustedKmerIndex(l_作業, C_k長);
            foreach (var (l_配列, l_回数) in p_配列群)
            {
                var l_塩基列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_位置 = 0; l_位置 + C_k長 <= l_塩基列.Length; l_位置++)
                {
                    for (var l_回 = 0; l_回 < l_回数; l_回++)
                    {
                        l_索引.V_登録(l_塩基列.AsSpan(l_位置, C_k長));
                    }
                }
            }

            _ = l_索引.V_カットオフ(p_カットオフ: 2UL);
            return l_索引;
        }


        #endregion
    }
}
