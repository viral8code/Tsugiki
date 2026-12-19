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
        /// 1 塩基の置換で、浅い側が深い側の 2 割を超える泡 (準種かもしれない) は潰さずに残す
        /// </summary>
        [Fact]
        public void 置換の泡は浅い側が2割を超えれば残す()
        {
            var l_ゲノム = Get_乱数配列(600, 42);
            var l_変異 = Get_置換(l_ゲノム, C_泡の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_変異[(C_泡の位置 - 40)..(C_泡の位置 + 40)], 6));
            _ = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), out var l_泡);
            Assert.Empty(l_泡);
            Assert.True(UnitigBuilder.Get_unitig群(l_索引).Count > 1);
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
            Assert.Equal(1, AssemblyApplication.Get_潰した泡の数(l_環, [l_泡], C_k長));
            Assert.Equal(0, AssemblyApplication.Get_潰した泡の数(l_環 with { A_形 = 配列の形.断片 }, [l_泡], C_k長));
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
