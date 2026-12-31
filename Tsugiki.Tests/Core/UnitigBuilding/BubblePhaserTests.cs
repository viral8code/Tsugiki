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
        /// 枝が 10k 塩基を超える泡も、少数側を別の配列に残して通す。100k 塩基を超える泡は切ったまま残す
        /// </summary>
        /// <param name="p_違いの数">k より短い間隔で続く違いの数</param>
        /// <param name="p_Is通す">通すか</param>
        [Theory]
        [InlineData(20, true)]
        [InlineData(100, true)]
        [InlineData(125, false)]
        public void 枝のとても長い泡は上限まで通す(int p_違いの数, bool p_Is通す)
        {
            var l_ゲノム = Get_乱数配列(400 + (p_違いの数 * (C_k長 - 5)), 65);
            var l_株B = Enumerable.Range(0, p_違いの数).Aggregate(l_ゲノム, static (x, i) => Get_置換(x, 200 + (i * (C_k長 - 5))));
            var l_パス = this.Get_リードのファイル((l_ゲノム, 6), (l_株B, 4));
            using var l_索引 = this.Get_索引((l_ゲノム, 12), (l_株B, 8));
            var l_深さ計 = new OriginalDepthMeter(l_索引, [l_パス]);
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, l_深さ計, p_Is多数側を通す: true, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            l_変異群 = BubblePhaser.Get_残った泡を通した変異(ref l_結果, C_k長, l_深さ計, l_変異群, [(l_パス, string.Empty)], BubblePopper.C_通す泡の長さの倍率);
            Assert.Equal(p_Is通す, l_結果.Count == 1);
            if (p_Is通す)
            {
                Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(l_結果[0]));
                var l_少数側 = Assert.Single(l_変異群).A_少数側の道;
                Assert.True(l_少数側.Length > BubblePopper.C_その他の泡の長さの倍率 * C_k長);
                Assert.True(l_株B.Contains(l_少数側, StringComparison.Ordinal) || Util.V_逆相補(l_株B).Contains(l_少数側, StringComparison.Ordinal));
            }
        }

        /// <summary>
        /// 道の長い泡は、外側がまた泡になるか分かれないときだけ候補にする (反復のコピーの違いは、外側で別々の場所へ分かれる)
        /// </summary>
        [Fact]
        public void 反復のコピーの違いらしい長い泡は候補にしない()
        {
            var (l_入口, l_道1, l_道2, l_出口) = (Get_乱数配列(200, 81), Get_乱数配列(500, 82), Get_乱数配列(500, 83), Get_乱数配列(200, 84));
            var (l_道A, l_道B) = (l_入口[^(C_k長 - 1)..] + l_道1 + l_出口[..(C_k長 - 1)], l_入口[^(C_k長 - 1)..] + l_道2 + l_出口[..(C_k長 - 1)]);
            List<string> l_株の違い = [l_入口, l_道A, l_道B, l_出口,];
            _ = Assert.Single(BubblePopper.Get_通す泡の候補(l_株の違い, C_k長));

            // 2 本の道の長さが大きく違う
            Assert.Empty(BubblePopper.Get_通す泡の候補([l_入口, l_道A, l_入口[^(C_k長 - 1)..] + l_道2[..50] + l_出口[..(C_k長 - 1)], l_出口,], C_k長));

            // 入口の前が 2 つの別の場所に分かれる
            List<string> l_反復 = [.. l_株の違い, Get_乱数配列(4_000, 85) + l_入口[..(C_k長 - 1)], Get_乱数配列(4_000, 86) + l_入口[..(C_k長 - 1)],];
            Assert.Empty(BubblePopper.Get_通す泡の候補(l_反復, C_k長));
            _ = Assert.Single(BubblePopper.Get_泡の候補(l_反復, C_k長, BubblePopper.C_通す泡の長さの倍率));

            // 入口の前の分かれ道が、また泡になって 1 本に戻る
            var l_前 = Get_乱数配列(200, 87);
            List<string> l_続く泡 = [.. l_株の違い, l_前, .. new[] { 88, 89, }.Select(x => l_前[^(C_k長 - 1)..] + Get_乱数配列(400, x) + l_入口[..(C_k長 - 1)]),];
            Assert.Equal(2, BubblePopper.Get_通す泡の候補(l_続く泡, C_k長).Count);

            // 入口の前の分かれ道が、泡ではない 3 本の道でも、先で 1 本に戻る
            List<string> l_絡み = [.. l_続く泡, l_前[^(C_k長 - 1)..] + Get_乱数配列(400, 90) + l_入口[..(C_k長 - 1)],];
            _ = Assert.Single(BubblePopper.Get_通す泡の候補(l_絡み, C_k長));

            // 片方の道だけが途切れるなら、別の場所へ続くとはみない。どちらも途切れるなら分からないので候補にしない
            List<string> l_途切れ = [.. l_株の違い, Get_乱数配列(4_000, 85) + l_入口[..(C_k長 - 1)], Get_乱数配列(600, 91) + l_入口[..(C_k長 - 1)],];
            _ = Assert.Single(BubblePopper.Get_通す泡の候補(l_途切れ, C_k長));
            List<string> l_どちらも途切れ = [.. l_株の違い, Get_乱数配列(700, 92) + l_入口[..(C_k長 - 1)], Get_乱数配列(600, 91) + l_入口[..(C_k長 - 1)],];
            Assert.Empty(BubblePopper.Get_通す泡の候補(l_どちらも途切れ, C_k長));
        }

        /// <summary>
        /// 本物の違いか決められない浅い枝でも、10k 塩基を超えるものは消さない
        /// </summary>
        /// <param name="p_違いの数">k より短い間隔で続く違いの数</param>
        /// <param name="p_Is残る">浅い枝が残るか</param>
        [Theory]
        [InlineData(6, false)]
        [InlineData(20, true)]
        public void 長い枝は浅くても消さない(int p_違いの数, bool p_Is残る)
        {
            var l_ゲノム = Get_乱数配列(400 + (p_違いの数 * (C_k長 - 5)), 66);
            var l_株B = Enumerable.Range(0, p_違いの数).Aggregate(l_ゲノム, static (x, i) => Get_置換(x, 200 + (i * (C_k長 - 5))));
            // 株 B のリードは 1 本ずつで、すべて順向き (片鎖)。深さは株 A の 1 割より浅い
            var l_パス = this.Get_リードのファイル((l_ゲノム, 14), (l_株B, 1));
            using var l_索引 = this.Get_索引((l_ゲノム, 28), (l_株B, 2));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, [l_パス]), p_Is多数側を通す: true, out _, out _, out _, [(l_パス, string.Empty)]);
            var l_株Bの一部 = l_株B.Substring(215, 60);
            Assert.Equal(p_Is残る, l_結果.Any(x => x.Contains(l_株Bの一部, StringComparison.Ordinal) || Util.V_逆相補(x).Contains(l_株Bの一部, StringComparison.Ordinal)));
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
        /// 浅くて本物の違いか決められないバブルも、少数側を別に残して通し、根拠が薄い印を付ける (深ければ付けない)
        /// </summary>
        /// <param name="p_間隔A">株 A のリードを取る間隔 (塩基)。深さは 120 / 間隔</param>
        /// <param name="p_間隔B">株 B のリードを取る間隔 (塩基)</param>
        /// <param name="p_Is薄い">根拠が薄い印が付くか</param>
        [Theory]
        [InlineData(6, 15, true)]
        [InlineData(3, 6, false)]
        public void 浅いバブルは印を付けて通す(int p_間隔A, int p_間隔B, bool p_Is薄い)
        {
            var (l_ゲノム, l_株B, l_本体, l_変異群) = this.Get_間隔で組んだ結果(p_間隔A, p_間隔B, p_Is多数側を通す: true);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_本体)));
            var l_変異 = Assert.Single(l_変異群);
            Assert.True(l_変異.A_Is通した);
            Assert.Equal(p_Is薄い, l_変異.A_Is根拠が薄い);
            Assert.True(l_株B.Contains(l_変異.A_少数側の道, StringComparison.Ordinal) || Util.V_逆相補(l_株B).Contains(l_変異.A_少数側の道, StringComparison.Ordinal));
        }

        /// <summary>
        /// 浅いバブルでも、切る書き方のときと、断片の和が足りないときは通さず、記録もしない
        /// </summary>
        /// <param name="p_間隔A">株 A のリードを取る間隔 (塩基)</param>
        /// <param name="p_間隔B">株 B のリードを取る間隔 (塩基)</param>
        /// <param name="p_Is多数側を通す">多数側を通す書き方か</param>
        [Theory]
        [InlineData(6, 15, false)]
        [InlineData(24, 40, true)]
        public void 通せない浅いバブルは記録しない(int p_間隔A, int p_間隔B, bool p_Is多数側を通す)
        {
            var (_, _, l_本体, l_変異群) = this.Get_間隔で組んだ結果(p_間隔A, p_間隔B, p_Is多数側を通す);
            Assert.True(l_本体.Count > 1);
            Assert.Empty(l_変異群);
        }

        /// <summary>
        /// 前後の配列がどちらも短ければ、浅いバブルを通さない (宿主などの短い断片どうしを延ばさない)
        /// </summary>
        /// <param name="p_長さ">2 つの株の長さ (違いは真ん中の 1 か所)</param>
        /// <param name="p_間隔A">株 A のリードを取る間隔 (塩基)</param>
        /// <param name="p_間隔B">株 B のリードを取る間隔 (塩基)</param>
        /// <param name="p_Is通す">通すか</param>
        [Theory]
        [InlineData(180, 3, 6, false)]
        [InlineData(400, 6, 15, true)]
        public void 短い断片どうしの浅いバブルは通さない(int p_長さ, int p_間隔A, int p_間隔B, bool p_Is通す)
        {
            var (_, _, l_本体, l_変異群) = this.Get_間隔で組んだ結果(p_間隔A, p_間隔B, p_Is多数側を通す: true, p_長さ);
            Assert.Equal(p_Is通す, l_本体.Count == 1);
            Assert.Equal(p_Is通す ? 1 : 0, l_変異群.Count);
        }

        /// <summary>
        /// 記録のないバブルは深くても通して、本物の違いなら印を付けない。隣のもつれも同じ呼び出しで通し、もう通す所がなければ何も変えない
        /// </summary>
        [Fact]
        public void 残ったバブルともつれを通し切る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 77);
            var (l_株B, l_株C) = (Get_置換(Get_置換(l_ゲノム, 200), 400), Get_置換(l_ゲノム, 410));
            var l_パス = this.Get_リードのファイル((l_ゲノム, 10), (l_株B, 5), (l_株C, 4));
            using var l_索引 = this.Get_索引((l_ゲノム, 20), (l_株B, 10), (l_株C, 8));
            var l_深さ計 = new OriginalDepthMeter(l_索引, [l_パス]);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.True(l_unitig群.Count > 5);

            var l_変異群 = BubblePhaser.Get_残りを通した変異(ref l_unitig群, C_k長, l_深さ計, [], [(l_パス, string.Empty)], []);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), UnitigBuilder.Get_正規向き(Assert.Single(l_unitig群)));
            Assert.True(l_変異群.Count >= 3);
            Assert.All(l_変異群, static x => Assert.True(x.A_Is通した && !x.A_Is根拠が薄い));

            Assert.Same(l_変異群, BubblePhaser.Get_残りを通した変異(ref l_unitig群, C_k長, l_深さ計, l_変異群, [(l_パス, string.Empty)], []));
        }

        /// <summary>
        /// 短い繰り返しの回数だけが違う道は、見分けられるまで前後を延ばして通す
        /// </summary>
        [Fact]
        public void 繰り返しの回数が違う道も通す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 78);
            var l_繰り返し = "ACTGA";
            string Get_株(int p_回数) => l_ゲノム[..300] + string.Concat(Enumerable.Repeat(l_繰り返し, p_回数)) + l_ゲノム[300..];
            var (l_株A, l_株B, l_株C) = (Get_株(5), Get_株(4), Get_株(3));
            var (l_本体, l_変異群) = this.Get_組んだ結果([(l_株A, 10), (l_株B, 5), (l_株C, 4)], p_Is多数側を通す: true);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_株A), UnitigBuilder.Get_正規向き(Assert.Single(l_本体)));
            Assert.Equal(2, l_変異群.Count(static x => x.A_Is通した));
        }

        /// <summary>
        /// 根拠の薄い少数側は、見出しに印を書く
        /// </summary>
        [Fact]
        public void 根拠が薄い印を見出しに書く()
        {
            var l_少数側 = new 形を決めた配列("ACGT", 配列の形.断片) { A_少数側 = new 少数側の印(1, 20, 0.35D, 泡の種類.置換, A_相のブロック: 3, A_Is根拠が薄い: true) };
            Assert.EndsWith(" phase_block=3 variant_evidence=low", AssemblyApplication.Get_見出し(2, l_少数側), StringComparison.Ordinal);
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
        /// 1 か所だけ違う 2 つの株から、決めた間隔で 1 本ずつ (向きは交互に) 取ったリードで組む
        /// </summary>
        /// <param name="p_間隔A">株 A のリードを取る間隔 (塩基)</param>
        /// <param name="p_間隔B">株 B のリードを取る間隔 (塩基)</param>
        /// <param name="p_Is多数側を通す">多数側を通す書き方か</param>
        /// <param name="p_長さ">株の長さ</param>
        /// <returns>株 A と株 B の配列、組んだ配列、泡の記録</returns>
        private (string A_株A, string A_株B, List<string> A_本体, List<変異の泡> A_変異群) Get_間隔で組んだ結果(int p_間隔A, int p_間隔B, bool p_Is多数側を通す, int p_長さ = C_ゲノム長)
        {
            var l_株A = Get_乱数配列(p_長さ, 61);
            var l_株B = Get_置換(l_株A, p_長さ / 2);
            var l_行 = new List<string>();
            foreach (var (l_配列, l_間隔) in new[] { (l_株A, p_間隔A), (l_株B, p_間隔B), })
            {
                for (var l_番 = 0; (l_番 * l_間隔) + C_リード長 <= l_配列.Length; l_番++)
                {
                    var l_リード = l_配列.Substring(l_番 * l_間隔, C_リード長);
                    l_行.AddRange(["@r", l_番 % 2 == 0 ? l_リード : Util.V_逆相補(l_リード), "+", new string('I', C_リード長)]);
                }
            }

            var l_パス = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式) + ".fastq");
            File.WriteAllLines(l_パス, l_行);
            using var l_索引 = this.Get_索引((l_株A, 20), (l_株B, 8));
            var l_深さ計 = new OriginalDepthMeter(l_索引, [l_パス]);
            var l_本体 = TipClipper.Get_先端を刈ったunitig群(l_索引, l_深さ計, p_Is多数側を通す, out _, out var l_変異群, out _, [(l_パス, string.Empty)]);
            if (p_Is多数側を通す)
            {
                l_変異群 = BubblePhaser.Get_残った泡を通した変異(ref l_本体, C_k長, l_深さ計, l_変異群, [(l_パス, string.Empty)]);
            }

            return (l_株A, l_株B, l_本体, l_変異群);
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
