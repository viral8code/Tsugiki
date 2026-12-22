using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// カットオフ未満で落ちた少数側の道を元のリードで確かめて拾い直す MinorPathRescuer と、鎖の偏りを比で見る泡の判定のテスト
    /// </summary>
    public class MinorPathRescuerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_rescue_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 600;

        /// <summary>
        /// 違いを置く位置
        /// </summary>
        private const int C_違いの位置 = 300;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// リードの始まりの間隔
        /// </summary>
        private const int C_リードの間隔 = 5;

        /// <summary>
        /// 多数側のリードを、始まりと向きごとに置く数
        /// </summary>
        private const int C_多数側の写し数 = 6;

        /// <summary>
        /// 組み上げに使う索引のカットオフ (少数側の k-mer はこれに届かない)
        /// </summary>
        private const ulong C_カットオフ = 40UL;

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
        public MinorPathRescuerTests()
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
        /// カットオフに届かない両鎖の置換 (1 割ほど) は、多数側を通したまま、拾い直した少数側として残す (本道は 1 本のまま)
        /// </summary>
        [Fact]
        public void カットオフ未満の置換を拾い直す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 51);
            var l_変異 = Get_置換(l_ゲノム, C_違いの位置);
            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, l_変異, p_Is両鎖: true);
            using (l_索引)
            {
                // 端はリードが薄くカットオフで欠けるが、違いの前後は 1 本に繋がる
                var l_本道 = Assert.Single(UnitigBuilder.Get_unitig群(l_索引));
                Assert.True(l_ゲノム.Contains(l_本道, StringComparison.Ordinal) || l_ゲノム.Contains(Util.V_逆相補(l_本道), StringComparison.Ordinal));
                var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out var l_潰した泡, out var l_変異群, out _);
                Assert.Equal([l_本道], l_結果);
                Assert.Empty(l_潰した泡);
                var l_少数 = Assert.Single(l_変異群);
                Assert.True(l_少数.A_Is通した);
                Assert.True(l_少数.A_Is拾い直した);
                Assert.Equal(泡の種類.置換, l_少数.A_種類);
                Assert.InRange(l_少数.A_割合, 0.10D, 0.20D);
                Assert.Equal((2 * C_k長) - 1, l_少数.A_少数側の道.Length);
                Assert.True(l_変異.Contains(l_少数.A_少数側の道, StringComparison.Ordinal) || l_変異.Contains(Util.V_逆相補(l_少数.A_少数側の道), StringComparison.Ordinal));
            }
        }

        /// <summary>
        /// 片方の鎖のリードにだけ出る違いは、カットオフ未満でも拾わない
        /// </summary>
        [Fact]
        public void 片鎖だけの違いは拾わない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 52);
            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, Get_置換(l_ゲノム, C_違いの位置), p_Is両鎖: false);
            using (l_索引)
            {
                var l_変異群 = MinorPathRescuer.Get_拾い直した変異(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, [l_パス]), new HashSet<string>());
                Assert.Empty(l_変異群);
            }
        }

        /// <summary>
        /// 連続 (ホモポリマー) の中の 1 塩基の欠失は、早く合流する短い泡として拾い直す
        /// </summary>
        [Fact]
        public void 連続の中の欠失を拾い直す()
        {
            var l_前 = Get_乱数配列(C_違いの位置, 53).TrimEnd('C');
            var l_ゲノム = (l_前 + "CCCCG" + Get_乱数配列(C_ゲノム長, 54))[..C_ゲノム長];
            var l_位置 = l_前.Length;
            var l_変異 = l_ゲノム[..l_位置] + l_ゲノム[(l_位置 + 1)..];
            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, l_変異, p_Is両鎖: true);
            using (l_索引)
            {
                var l_変異群 = MinorPathRescuer.Get_拾い直した変異(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, [l_パス]), new HashSet<string>());
                var l_少数 = Assert.Single(l_変異群);
                Assert.Equal(l_少数.A_多数側の道.Length - 1, l_少数.A_少数側の道.Length);
                // 4 連続の C の 1 つが欠けると、2 本は出口の k-1 塩基より 3 塩基長く同じ配列で終わるので、その分だけ短い泡になる
                Assert.Equal((2 * C_k長) - 2 - 3, l_少数.A_少数側の道.Length);
                Assert.True(l_変異.Contains(l_少数.A_少数側の道, StringComparison.Ordinal) || l_変異.Contains(Util.V_逆相補(l_少数.A_少数側の道), StringComparison.Ordinal));
            }
        }

        /// <summary>
        /// もう残した少数側と k-mer を共有する道は拾わない
        /// </summary>
        [Fact]
        public void 残した少数側と同じ違いは拾わない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 55);
            var l_変異 = Get_置換(l_ゲノム, C_違いの位置);
            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, l_変異, p_Is両鎖: true);
            using (l_索引)
            {
                var l_除く = new HashSet<string>(StringComparer.Ordinal) { UnitigBuilder.Get_正規向き(l_変異.Substring(C_違いの位置 - 3, C_k長)) };
                Assert.Empty(MinorPathRescuer.Get_拾い直した変異(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, [l_パス]), l_除く));
            }
        }

        /// <summary>
        /// 切る書き方では、カットオフ未満の違いを拾い直さない
        /// </summary>
        [Fact]
        public void 切る書き方では拾い直さない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 56);
            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, Get_置換(l_ゲノム, C_違いの位置), p_Is両鎖: true);
            using (l_索引)
            {
                _ = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: false, out _, out var l_変異群, out _);
                Assert.Empty(l_変異群);
            }
        }

        /// <summary>
        /// 泡の判定で鎖の偏りを比でも見ると、両鎖に釣り合って出る 1 割未満の違いは本物とみるが、片鎖だけの違いは今までどおり読み誤り
        /// </summary>
        [Fact]
        public void 鎖の偏りを比で見る()
        {
            var l_道1 = Get_乱数配列((2 * C_k長) - 1, 57);
            var l_道2 = Get_置換(l_道1, C_k長 - 1);
            var l_多数 = new 鎖ごとの深さ(500D, 250D, 250D);
            var l_釣り合う = new 鎖ごとの深さ(25D, 13D, 12D);
            var l_片鎖 = new 鎖ごとの深さ(25D, 25D, 0D);
            Assert.Equal(泡の判定.誤り, BubblePopper.Get_判定(l_道1, l_道2, 泡の種類.置換, l_多数, l_釣り合う));
            Assert.Equal(泡の判定.変異, BubblePopper.Get_判定(l_道1, l_道2, 泡の種類.置換, l_多数, l_釣り合う, p_Is比で片鎖を見る: true));
            Assert.Equal(泡の判定.誤り, BubblePopper.Get_判定(l_道1, l_道2, 泡の種類.置換, l_多数, l_片鎖, p_Is比で片鎖を見る: true));
            Assert.Equal(泡の判定.誤り, BubblePopper.Get_判定(l_道1, l_道2, 泡の種類.置換, l_多数, new 鎖ごとの深さ(25D, 22D, 3D), p_Is比で片鎖を見る: true));
        }

        /// <summary>
        /// 除いた k-mer は、控えがあれば出現回数ごと控えへ移る
        /// </summary>
        [Fact]
        public void 除いたkmerを控えへ移す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 58);
            var (l_索引, _) = this.Get_索引とリード(l_ゲノム, Get_置換(l_ゲノム, C_違いの位置), p_Is両鎖: true);
            using (l_索引)
            {
                var l_kmer = Util.V_変換_塩基列(l_ゲノム.Substring(100, C_k長));
                var l_回数 = l_索引.Get_カバレッジ(l_kmer);
                Assert.True(l_回数 >= C_カットオフ);
                l_索引.V_除去(l_kmer);
                Assert.False(l_索引.Haskmer(l_kmer));
                Assert.Equal(l_回数, l_索引.Get_控えカバレッジ(l_kmer));
            }
        }

        /// <summary>
        /// k 以内に 2 つの置換を持つ株は、両方の違いを持つ 1 本の少数側として拾い直す (違いを 1 つだけ持つ、無い組み合わせの道は書かない)
        /// </summary>
        /// <param name="p_間隔">2 つの置換の間隔</param>
        [Theory]
        [InlineData(3)]
        [InlineData(11)]
        [InlineData(18)]
        public void k以内の2つの置換を1本で拾い直す(int p_間隔)
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 60 + p_間隔);
            var l_変異 = Get_置換(Get_置換(l_ゲノム, C_違いの位置), C_違いの位置 + p_間隔);
            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, l_変異, p_Is両鎖: true);
            using (l_索引)
            {
                var l_変異群 = MinorPathRescuer.Get_拾い直した変異(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, [l_パス]), new HashSet<string>());
                var l_少数 = Assert.Single(l_変異群);
                Assert.True(l_少数.A_Is拾い直した);
                Assert.Equal(泡の種類.その他, l_少数.A_種類);
                Assert.Equal((2 * C_k長) - 1 + p_間隔, l_少数.A_少数側の道.Length);
                Assert.True(l_変異.Contains(l_少数.A_少数側の道, StringComparison.Ordinal) || l_変異.Contains(Util.V_逆相補(l_少数.A_少数側の道), StringComparison.Ordinal));
                Assert.InRange(l_少数.A_割合, 0.10D, 0.20D);
            }
        }

        /// <summary>
        /// 2 から 3 塩基の挿入・欠失だけの株と、置換の後に挿入・欠失が続く株 (逆も) を、それぞれ 1 本の少数側として拾い直す
        /// </summary>
        /// <param name="p_手順">違いの並び (S は置換、D2 は 2 塩基の欠失、I2 は 2 塩基の挿入。位置は違いの位置からのずれ)</param>
        [Theory]
        [InlineData("D2@0")]
        [InlineData("D3@0")]
        [InlineData("I2@0")]
        [InlineData("I3@0")]
        [InlineData("S@0,D2@10")]
        [InlineData("S@0,I2@12")]
        [InlineData("D2@0,S@9")]
        [InlineData("S@0,S@6,D1@14")]
        public void 挿入と欠失を含む株を1本で拾い直す(string p_手順)
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 70 + p_手順.Length);
            var l_変異 = l_ゲノム;
            // 後ろの違いから当てる (前の位置がずれない)
            foreach (var l_手 in p_手順.Split(',').Reverse())
            {
                var l_位置 = C_違いの位置 + int.Parse(l_手.Split('@')[1], System.Globalization.CultureInfo.InvariantCulture);
                l_変異 = l_手[0] switch
                {
                    'S' => Get_置換(l_変異, l_位置),
                    'D' => l_変異.Remove(l_位置, l_手[1] - '0'),
                    _ => l_変異.Insert(l_位置, Get_乱数配列(l_手[1] - '0', 99)),
                };
            }

            var (l_索引, l_パス) = this.Get_索引とリード(l_ゲノム, l_変異, p_Is両鎖: true);
            using (l_索引)
            {
                var l_変異群 = MinorPathRescuer.Get_拾い直した変異(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, [l_パス]), new HashSet<string>());
                var l_少数 = Assert.Single(l_変異群);
                Assert.True(l_少数.A_Is拾い直した);
                Assert.True(l_変異.Contains(l_少数.A_少数側の道, StringComparison.Ordinal) || l_変異.Contains(Util.V_逆相補(l_少数.A_少数側の道), StringComparison.Ordinal));
                Assert.InRange(l_少数.A_割合, 0.10D, 0.20D);
            }
        }

        /// <summary>
        /// 長い連続 (6 塩基以上) の中で同じ塩基を足すか除くだけの挿入・欠失は、ずれと見分けられないので続く違いにせず、道どうしで連続の長さだけ違うものはホモポリマーの長さ違いとみる
        /// </summary>
        [Fact]
        public void 連続の長さ違いは続く違いにしない()
        {
            var l_本道 = Util.V_変換_塩基列("ACGTACCCCCCCCGTTAG");
            // 位置 5 から C が 8 つ続く
            Assert.True(MinorPathRescuer.Isホモポリマーの長さ違い(l_本道, 6, [l_本道[8]], 3));
            Assert.True(MinorPathRescuer.Isホモポリマーの長さ違い(l_本道, 13, Util.V_変換_塩基列("CC"), 0));
            Assert.False(MinorPathRescuer.Isホモポリマーの長さ違い(l_本道, 13, Util.V_変換_塩基列("CG"), 0));
            Assert.False(MinorPathRescuer.Isホモポリマーの長さ違い(l_本道, 1, [l_本道[3]], 3));

            // 道どうしで、連続の長さだけが 2 から 3 塩基違うものはホモポリマーの長さ違いとみる
            Assert.True(MinorPathRescuer.Is連続の長さだけ違う("ACGTACCCCCCCCGTTAG", "ACGTACCCCCCGTTAG"));
            Assert.False(MinorPathRescuer.Is連続の長さだけ違う("ACGTACCCCCCCCGTTAG", "ACGTACCCCCCCGTTAG"));
            Assert.False(MinorPathRescuer.Is連続の長さだけ違う("ACGTACCCCGTTAG", "ACGTACCGTTAG"));
            Assert.False(MinorPathRescuer.Is連続の長さだけ違う("ACGTACCCCCCCCGTTAG", "ACGTACCCCCCCCTAG"));
        }

        /// <summary>
        /// 違いの所が近くの本道の逆向きの写しなら折り返しの道とみ、置換が固まっただけなら折り返しとみない
        /// </summary>
        [Fact]
        public void 折り返しの道を見分ける()
        {
            var l_まわり = Get_乱数配列(200, 61);
            var l_逆の写し = Util.V_逆相補(l_まわり.Substring(120, 40));
            Assert.True(MinorPathRescuer.Is折り返しの道(l_まわり.Substring(60, 10) + l_逆の写し, l_まわり));
            var l_置換 = Get_置換(Get_置換(l_まわり.Substring(60, 40), 15), 25);
            Assert.False(MinorPathRescuer.Is折り返しの道(l_置換, l_まわり));
        }

        /// <summary>
        /// 拾い直した少数側には rescued=true、通した少数側の割合の合計が半分を超える親には mixture=possible を付ける
        /// </summary>
        [Fact]
        public void 拾い直した印と混ざりの印を見出しに書く()
        {
            var l_親 = new 形を決めた配列(Get_乱数配列(300, 59), 配列の形.断片) { A_少数側の数 = 9, A_少数側の割合の合計 = 0.6D };
            Assert.Contains(" variants=9 mixture=possible", AssemblyApplication.Get_見出し(1, l_親), StringComparison.Ordinal);
            Assert.DoesNotContain("mixture", AssemblyApplication.Get_見出し(1, l_親 with { A_少数側の割合の合計 = 0.5D }), StringComparison.Ordinal);
            var l_少数側 = new 形を決めた配列("ACGT", 配列の形.断片) { A_少数側 = new 少数側の印(1, 10, 0.05D, 泡の種類.置換, A_Is拾い直した: true) };
            Assert.EndsWith(" variant_type=substitution rescued=true", AssemblyApplication.Get_見出し(2, l_少数側), StringComparison.Ordinal);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 多数側と少数側のリードを書き、そのリードで k-mer を数えてカットオフ未満を控えた索引を作る
        /// </summary>
        /// <param name="p_ゲノム">多数側の配列</param>
        /// <param name="p_変異">少数側の配列 (違いの近くのリードだけ使う)</param>
        /// <param name="p_Is両鎖">少数側のリードを両鎖に置くか (偽なら順鎖だけ、2 倍置く)</param>
        /// <returns>索引と、リードのファイル</returns>
        private (TrustedKmerIndex A_索引, string A_パス) Get_索引とリード(string p_ゲノム, string p_変異, bool p_Is両鎖)
        {
            List<string> l_リード群 = [];
            for (var l_始まり = 0; l_始まり + C_リード長 <= p_ゲノム.Length; l_始まり += C_リードの間隔)
            {
                for (var l_回 = 0; l_回 < C_多数側の写し数; l_回++)
                {
                    l_リード群.Add(p_ゲノム.Substring(l_始まり, C_リード長));
                    l_リード群.Add(Util.V_逆相補(p_ゲノム.Substring(l_始まり, C_リード長)));
                }
            }

            for (var l_始まり = C_違いの位置 - C_リード長 + 10; l_始まり < C_違いの位置 - 10; l_始まり += C_リードの間隔)
            {
                var l_リード = p_変異.Substring(l_始まり, C_リード長);
                l_リード群.Add(l_リード);
                l_リード群.Add(p_Is両鎖 ? Util.V_逆相補(l_リード) : l_リード);
            }

            var l_パス = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式) + ".fastq");
            File.WriteAllLines(l_パス, l_リード群.SelectMany(x => new[] { "@r", x, "+", new string('I', x.Length) }));
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            var l_索引 = new TrustedKmerIndex(l_作業, C_k長);
            foreach (var l_リード in l_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_リード);
                for (var l_位置 = 0; l_位置 + C_k長 <= l_塩基列.Length; l_位置++)
                {
                    l_索引.V_登録(l_塩基列.AsSpan(l_位置, C_k長));
                }
            }

            l_索引.V_適用_カットオフ(C_カットオフ, MinorPathRescuer.C_控えの下限);
            return (l_索引, l_パス);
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

        #endregion
    }
}
