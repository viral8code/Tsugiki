using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// BubblePhaser (切ったまま残す泡を元のリードの連鎖で株ごとにまとめて通す、もつれをほどく) のテスト
    /// </summary>
    public class BubblePhaserTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_phase_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長 (枝を見分ける窓が収まる長さ)
        /// </summary>
        private const int C_k長 = 31;

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 600;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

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
        public BubblePhaserTests()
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
        /// 2 つの株にきれいに分かれる断片の数えは連鎖とみて、枝の番号が入れ替わるかを返す
        /// </summary>
        [Fact]
        public void きれいに分かれる断片は連鎖とみる()
        {
            Assert.True(BubblePhaser.Get_連鎖(new int[,] { { 0, 50 }, { 16, 0 } }, 20, 30, 36));
            Assert.False(BubblePhaser.Get_連鎖(new int[,] { { 40, 1 }, { 0, 12 } }, 20, 30, 23));
        }

        /// <summary>
        /// 組み換えの形が多い、片方の株しか見えない、断片が少ない・位置が偏る・向きが偏るなら、連鎖とみない
        /// </summary>
        [Fact]
        public void 根拠の弱い断片は連鎖とみない()
        {
            Assert.Null(BubblePhaser.Get_連鎖(new int[,] { { 30, 10 }, { 8, 20 } }, 20, 30, 38));
            Assert.Null(BubblePhaser.Get_連鎖(new int[,] { { 50, 0 }, { 0, 1 } }, 20, 30, 21));
            Assert.Null(BubblePhaser.Get_連鎖(new int[,] { { 5, 0 }, { 0, 4 } }, 20, 5, 4));
            Assert.Null(BubblePhaser.Get_連鎖(new int[,] { { 30, 0 }, { 0, 20 } }, 3, 25, 25));
            Assert.Null(BubblePhaser.Get_連鎖(new int[,] { { 30, 0 }, { 0, 20 } }, 20, 50, 0));
        }

        /// <summary>
        /// 枝の深さの和が前後の配列と合う泡だけ通す
        /// </summary>
        [Fact]
        public void 枝の深さの和が前後と合う泡だけ扱う()
        {
            Assert.True(BubblePhaser.Is深さが合う(100, 90, 120));
            Assert.True(BubblePhaser.Is深さが合う(100, 50, 140));
            Assert.False(BubblePhaser.Is深さが合う(100, 300, 400));
            Assert.False(BubblePhaser.Is深さが合う(300, 90, 100));
            Assert.False(BubblePhaser.Is深さが合う(8, 9, 9));
            Assert.False(BubblePhaser.Is深さが合う(100, null, null));
        }

        /// <summary>
        /// 少数側の多い 2 つの泡は、連鎖で同じ株の枝を選んで 1 本に通し、もう一方の株の道を少数側として残す
        /// </summary>
        [Fact]
        public void 連鎖する泡は同じ株の枝で通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 61);
            var l_株A = Get_置換(l_ゲノム, 300);
            var l_株B = Get_置換(l_ゲノム, 200);
            var l_パス = this.Get_リードのファイル((l_株A, 13), (l_株B, 7));
            using var l_索引 = this.Get_索引((l_株A, 26), (l_株B, 14));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);

            var l_本体 = Assert.Single(l_結果);
            Assert.True(string.Equals(l_本体, l_株A, StringComparison.Ordinal) || string.Equals(l_本体, Util.V_逆相補(l_株A), StringComparison.Ordinal));
            var l_変異 = Assert.Single(l_変異群);
            Assert.True(l_変異.A_Is通した);
            Assert.Equal(1, l_変異.A_相のブロック);
            Assert.False(l_変異.A_Is同点);
            Assert.InRange(l_変異.A_割合, 0.25D, 0.4D);
            // 少数側の道は株 B の 2 つの違いを両方持つ
            var l_少数側 = l_株A.Contains(l_変異.A_多数側の道, StringComparison.Ordinal) ? l_変異.A_少数側の道 : Util.V_逆相補(l_変異.A_少数側の道);
            Assert.Contains(l_少数側, l_株B, StringComparison.Ordinal);
            Assert.True(l_少数側.Length > 100);
        }

        /// <summary>
        /// 6 塩基の欠失のある少数派は、隣の置換と連鎖して、同じ株の枝で通す
        /// </summary>
        [Fact]
        public void 長さの違う泡も同じ株の枝で通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 63);
            var l_株B = Get_置換(l_ゲノム, 200).Remove(300, 6);
            var l_パス = this.Get_リードのファイル((l_ゲノム, 13), (l_株B, 7));
            using var l_索引 = this.Get_索引((l_ゲノム, 26), (l_株B, 14));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_結果)));
            var l_変異 = Assert.Single(l_変異群);
            Assert.True(l_変異.A_Is通した);
            Assert.Equal(6, l_変異.A_多数側の道.Length - l_変異.A_少数側の道.Length);
            Assert.True(l_株B.Contains(l_変異.A_少数側の道, StringComparison.Ordinal) || Util.V_逆相補(l_株B).Contains(l_変異.A_少数側の道, StringComparison.Ordinal));
        }

        /// <summary>
        /// 違いが k より短い間隔で続いて枝が長くなった泡も通す
        /// </summary>
        [Fact]
        public void 枝の長い泡も通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 64);
            var l_株B = Enumerable.Range(0, 6).Aggregate(l_ゲノム, static (x, i) => Get_置換(x, 180 + (i * (C_k長 - 5))));
            var l_パス = this.Get_リードのファイル((l_ゲノム, 13), (l_株B, 7));
            using var l_索引 = this.Get_索引((l_ゲノム, 26), (l_株B, 14));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_結果)));
            Assert.True(Assert.Single(l_変異群).A_少数側の道.Length > 3 * C_k長);
        }

        /// <summary>
        /// リードを渡さなければ、今までどおり少数側の多い泡は切ったまま残す
        /// </summary>
        [Fact]
        public void リードがなければ切ったまま残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 61);
            var l_株A = Get_置換(l_ゲノム, 300);
            var l_株B = Get_置換(l_ゲノム, 200);
            using var l_索引 = this.Get_索引((l_株A, 26), (l_株B, 14));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out _, out var l_変異群, out _);
            Assert.True(l_結果.Count > 1);
            Assert.Equal(2, l_変異群.Count(static x => !x.A_Is通した));
        }

        /// <summary>
        /// 切る書き方では、リードを渡しても泡を通さない
        /// </summary>
        [Fact]
        public void 切る書き方では連鎖で通さない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 61);
            var l_株A = Get_置換(l_ゲノム, 300);
            var l_株B = Get_置換(l_ゲノム, 200);
            var l_パス = this.Get_リードのファイル((l_株A, 13), (l_株B, 7));
            using var l_索引 = this.Get_索引((l_株A, 26), (l_株B, 14));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: false, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            Assert.True(l_結果.Count > 1);
            Assert.All(l_変異群, static x => Assert.False(x.A_Is通した));
        }

        /// <summary>
        /// k 以内の 2 つの違いを 3 つの株が持つもつれは、断片の多い道を通し、ほかの道を同じブロックの少数側として残す
        /// </summary>
        [Fact]
        public void もつれは断片の多い道で通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 63);
            var l_株1 = l_ゲノム;
            var l_株2 = Get_置換(l_ゲノム, 280);
            var l_株3 = Get_置換(l_ゲノム, 300);
            var l_パス = this.Get_リードのファイル((l_株1, 10), (l_株2, 6), (l_株3, 4));
            using var l_索引 = this.Get_索引((l_株1, 20), (l_株2, 12), (l_株3, 8));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);

            var l_本体 = Assert.Single(l_結果);
            Assert.True(string.Equals(l_本体, l_株1, StringComparison.Ordinal) || string.Equals(l_本体, Util.V_逆相補(l_株1), StringComparison.Ordinal));
            Assert.Equal(2, l_変異群.Count);
            Assert.All(l_変異群, static x => Assert.Equal(1, x.A_相のブロック));
        }

        /// <summary>
        /// 3 つの株の 1 つに欠失があって道の長さが違うもつれも、断片の多い道を通す
        /// </summary>
        [Fact]
        public void 長さの違うもつれも断片の多い道で通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 67);
            var l_株2 = Get_置換(l_ゲノム, 280);
            var l_株3 = l_ゲノム.Remove(292, 5);
            var l_パス = this.Get_リードのファイル((l_ゲノム, 10), (l_株2, 6), (l_株3, 4));
            using var l_索引 = this.Get_索引((l_ゲノム, 20), (l_株2, 12), (l_株3, 8));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_結果)));
            Assert.Equal(2, l_変異群.Count);
            Assert.Equal(5, l_変異群.Max(static x => x.A_多数側の道.Length - x.A_少数側の道.Length));
        }

        /// <summary>
        /// 芯の長い道は 1 本のリードに収まる位置が少ない分だけ、数を増やしてそろえる (長さが同じなら変えない)
        /// </summary>
        [Fact]
        public void 芯の長さで断片の数をそろえる()
        {
            // 平均リード長 150: 芯 31 は 120 か所、芯 91 は 60 か所に収まる
            Assert.Equal([100, 120], BubblePhaser.Get_長さで補正した数([100, 60], [31, 91], 150D));
            Assert.Equal([100, 60], BubblePhaser.Get_長さで補正した数([100, 60], [40, 40], 150D));
        }

        /// <summary>
        /// 配列の違う浅い行き止まりの枝は、多数側を通す書き方でリードを渡したときだけ刈って繋ぐ
        /// </summary>
        [Fact]
        public void 浅い行き止まりの枝を刈って繋ぐ()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 65);
            var l_枝 = l_ゲノム[230..300] + Get_乱数配列(31, 66);
            var l_ゲノムのリード = this.Get_リードのファイル((l_ゲノム, 10));
            var l_枝のリード = Path.Combine(this._作業ディレクトリ, "tip.fastq");
            // 枝は本道 (240 倍ほど) の 7% ほど。5% 以下の枝は、ライブラリがなくても先に外される (WeakLinkTrimmer)
            File.WriteAllLines(l_枝のリード, Enumerable.Range(0, 9).SelectMany(_ => new[] { "@t", l_枝, "+", new string('I', l_枝.Length), "@u", Util.V_逆相補(l_枝), "+", new string('I', l_枝.Length), }));
            var l_パス = Path.Combine(this._作業ディレクトリ, "all.fastq");
            File.WriteAllLines(l_パス, File.ReadAllLines(l_ゲノムのリード).Concat(File.ReadAllLines(l_枝のリード)));

            using var l_索引 = this.Get_索引((l_ゲノム, 20), (l_枝, 2));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out _, out _, [(l_パス, string.Empty)]);
            var l_本体 = Assert.Single(l_結果);
            Assert.Equal(C_ゲノム長, l_本体.Length);

            using var l_索引2 = this.Get_索引((l_ゲノム, 20), (l_枝, 2));
            Assert.True(TipClipper.Get_先端を刈ったunitig群(l_索引2, new OriginalDepthMeter(l_索引2, [l_パス]), p_Is多数側を通す: true, out _, out _, out _).Count > 1);
        }

        /// <summary>
        /// 株が 6 つあって道が 5 本以上になる広いもつれも、断片の多い株の道で 1 本に通し、ほかの株を少数側に残す
        /// </summary>
        [Fact]
        public void 道の多いもつれも断片の多い道で通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 71);
            var l_株群 = Get_六つの株(l_ゲノム);
            var (l_本体, l_変異群) = this.Get_組んだ結果([.. l_株群.Select(static (x, i) => (x, i == 0 ? 10 : 4))], p_Is多数側を通す: true);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_本体)));
            Assert.True(l_変異群.Count >= 4);
            Assert.All(l_変異群, static x => Assert.True(x.A_Is通した));
            Assert.All(l_変異群, x => Assert.Contains(l_株群, y => y.Contains(x.A_少数側の道, StringComparison.Ordinal) || Util.V_逆相補(y).Contains(x.A_少数側の道, StringComparison.Ordinal)));
        }

        /// <summary>
        /// 違う所がリードの 6 割より長いもつれは、窓ごとの支えで断片の多い株の道を通す
        /// </summary>
        [Fact]
        public void 違う所の長いもつれは窓ごとの支えで通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 72);
            // 25 塩基おきの違い 5 か所 (100 塩基)。前後の 10 塩基を足すと、リード長 150 の 6 割 (90) を超える
            int[] l_位置群 = [250, 275, 300, 325, 350];
            var l_株群 = l_位置群.Select(x => Get_置換(l_ゲノム, x)).Prepend(l_ゲノム).ToList();
            var (l_本体, l_変異群) = this.Get_組んだ結果([.. l_株群.Select(static (x, i) => (x, i == 0 ? 10 : 4))], p_Is多数側を通す: true);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_本体)));
            Assert.Equal(5, l_変異群.Count(static x => x.A_Is通した));
        }

        /// <summary>
        /// 道の多いもつれでも、切る書き方と、リードを渡さないときは切ったまま残す
        /// </summary>
        [Fact]
        public void 切る書き方とリードなしでは道の多いもつれを通さない()
        {
            var l_株群 = Get_六つの株(Get_乱数配列(C_ゲノム長, 71)).Select(static (x, i) => (A_配列: x, A_本数: i == 0 ? 10 : 4)).ToArray();
            Assert.True(this.Get_組んだ結果(l_株群, p_Is多数側を通す: false).A_本体.Count > 1);
            using var l_索引 = this.Get_索引([.. l_株群.Select(static x => (x.A_配列, 2 * x.A_本数))]);
            Assert.True(TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out _, out _, out _).Count > 1);
        }

        /// <summary>
        /// どの道の支えも 10 断片に届かなければ、切ったまま残す
        /// </summary>
        [Fact]
        public void 支えの足りない広いもつれは切ったまま残す()
        {
            var l_株群 = Get_六つの株(Get_乱数配列(C_ゲノム長, 71));
            using var l_索引 = this.Get_索引([.. l_株群.Select(static (x, i) => (x, i == 0 ? 20 : 8))]);
            // 元のリードは、もつれの所を含むものが 1 本もない
            var l_パス = this.Get_リードのファイル((l_株群[0][..260], 5));
            var l_深さ計 = new OriginalDepthMeter(l_索引, [l_パス]);
            var l_本体 = TipClipper.Get_先端を刈ったunitig群(l_索引, l_深さ計, p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            var l_前の本数 = l_本体.Count;
            Assert.Equal(l_変異群.Count, BubblePhaser.Get_広いもつれを通した変異(ref l_本体, C_k長, l_深さ計, l_変異群, [(l_パス, string.Empty)], []).Count);
            Assert.True(l_本体.Count > 1);
            Assert.Equal(l_前の本数, l_本体.Count);
        }

        /// <summary>
        /// 2k 塩基以上 3k-1 塩基以下の行き止まりの枝が、もつれの中に入ってくるときと、入口から直に出るときも通す
        /// </summary>
        /// <param name="p_Is入口から">真なら入口から出る枝、偽ならもつれの中に入ってくる枝</param>
        /// <param name="p_分岐点">枝が本道と分かれる (合わさる) 位置。235 は、道が分かれる 250 より手前で、間に共通の短い配列が挟まる</param>
        [Theory]
        [InlineData(false, 290)]
        [InlineData(true, 275)]
        [InlineData(true, 235)]
        public void 行き止まりの枝が付くもつれも通す(bool p_Is入口から, int p_分岐点)
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 71);
            var l_株群 = Get_六つの株(l_ゲノム);
            // 枝の長さは、どちらも分岐点から先が 40 塩基 (k-1 塩基の重なりを足して 70 塩基、2k-1 = 61 より長い)。もつれの違いは 280〜320
            var l_ずれ = Get_乱数配列(40, 90);
            var l_枝 = p_Is入口から ? l_ゲノム[(p_分岐点 - 75)..p_分岐点] + l_ずれ : l_ずれ + l_ゲノム[p_分岐点..(p_分岐点 + 60)];
            var (l_本体, _) = this.Get_組んだ結果([.. l_株群.Select(static (x, i) => (x, i == 0 ? 10 : 4)), (l_枝, 6)], p_Is多数側を通す: true);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(l_本体.MaxBy(static x => x.Length)!));
        }

        /// <summary>
        /// 入口が 3k 塩基に届かない短い断片の広いもつれは、支えがあっても通さない
        /// </summary>
        [Fact]
        public void 短い断片の広いもつれは通さない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 71);
            // 株の先頭を 200 塩基切り落とすと、道が分かれる 280 までの入口は 80 塩基 (3k = 93 より短い)
            var l_株群 = Get_六つの株(l_ゲノム).Select(static (x, i) => (x[200..], i == 0 ? 10 : 4)).ToArray();
            Assert.True(this.Get_組んだ結果(l_株群, p_Is多数側を通す: true).A_本体.Count > 1);
            Assert.Equal(C_ゲノム長 - 180, Assert.Single(this.Get_組んだ結果([.. Get_六つの株(l_ゲノム).Select(static (x, i) => (x[180..], i == 0 ? 10 : 4))], p_Is多数側を通す: true).A_本体).Length);
        }

        /// <summary>
        /// 途中の配列に、もつれの外の長い配列が付くなら (反復の疑い)、通さない
        /// </summary>
        [Fact]
        public void 外の長い配列が付くもつれは通さない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 71);
            var l_株群 = Get_六つの株(l_ゲノム);
            var l_外 = Get_乱数配列(300, 91) + l_ゲノム[290..350] + Get_乱数配列(300, 92);
            var (l_本体, _) = this.Get_組んだ結果([.. l_株群.Select(static (x, i) => (x, i == 0 ? 10 : 4)), (l_外, 10)], p_Is多数側を通す: true);
            Assert.DoesNotContain(l_本体, x => x.Length >= C_ゲノム長);
        }

        /// <summary>
        /// 相のブロックの少数側は、見出しにブロックの番号と同点の印を書く
        /// </summary>
        [Fact]
        public void 相のブロックを見出しに書く()
        {
            var l_少数側 = new 形を決めた配列("ACGT", 配列の形.断片) { A_少数側 = new 少数側の印(1, 20, 0.45D, 泡の種類.その他, A_相のブロック: 3, A_Is同点: true) };
            var l_見出し = AssemblyApplication.Get_見出し(2, l_少数側);
            Assert.Contains(" variant=minor variant_of=1 variant_at=20 variant_fraction=0.450 variant_type=other phase_block=3 phase_tie=true", l_見出し, StringComparison.Ordinal);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 元のゲノムと、280・290・300・310・320 の 1 か所ずつが違う 5 つの株 (k 以内に違いが続き、道が 5 本以上になる)
        /// </summary>
        /// <param name="p_ゲノム">元のゲノム</param>
        /// <returns>株の配列 (先頭が元のゲノム)</returns>
        private static List<string> Get_六つの株(string p_ゲノム)
        {
            return [p_ゲノム, .. Enumerable.Range(0, 5).Select(x => Get_置換(p_ゲノム, 280 + (10 * x)))];
        }

        /// <summary>
        /// 株ごとの本数のリードと、その 2 倍の回数を数えた索引から組む
        /// </summary>
        /// <param name="p_株群">株の配列と、位置ごとのリードの本数</param>
        /// <param name="p_Is多数側を通す">多数側を通す書き方か</param>
        /// <returns>組んだ配列と泡の記録</returns>
        private (List<string> A_本体, List<変異の泡> A_変異群) Get_組んだ結果((string A_配列, int A_本数)[] p_株群, bool p_Is多数側を通す)
        {
            var l_パス = this.Get_リードのファイル(p_株群);
            using var l_索引 = this.Get_索引([.. p_株群.Select(static x => (x.A_配列, 2 * x.A_本数))]);
            var l_深さ計 = new OriginalDepthMeter(l_索引, [l_パス]);
            HashSet<string> l_数えられない泡 = new(StringComparer.Ordinal);
            var l_本体 = TipClipper.Get_先端を刈ったunitig群(l_索引, l_深さ計, p_Is多数側を通す, out _, out var l_変異群, out _, [(l_パス, string.Empty)], p_数えられない泡: l_数えられない泡);
            // 切る書き方では、広いもつれの段を呼ばない (AssemblyApplication と同じ)
            if (p_Is多数側を通す)
            {
                l_変異群 = BubblePhaser.Get_広いもつれを通した変異(ref l_本体, C_k長, l_深さ計, l_変異群, [(l_パス, string.Empty)], l_数えられない泡);
            }

            return (l_本体, l_変異群);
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
        /// 株ごとに、5 塩基ずつずらしたリードを決めた本数ずつ、向きを交互にして書いた FASTQ を作る (シングルエンド)
        /// </summary>
        /// <param name="p_株群">株の配列と、位置ごとのリードの本数</param>
        /// <returns>ファイルのパス</returns>
        private string Get_リードのファイル(params (string A_配列, int A_本数)[] p_株群)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式) + ".fastq");
            var l_行 = new List<string>();
            foreach (var (l_配列, l_本数) in p_株群)
            {
                for (var l_位置 = 0; l_位置 + C_リード長 <= l_配列.Length; l_位置 += 5)
                {
                    for (var l_回 = 0; l_回 < l_本数; l_回++)
                    {
                        var l_リード = l_配列.Substring(l_位置, C_リード長);
                        l_行.AddRange(["@r", l_回 % 2 == 0 ? l_リード : Util.V_逆相補(l_リード), "+", new string('I', C_リード長)]);
                    }
                }
            }

            File.WriteAllLines(l_パス, l_行);
            return l_パス;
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
