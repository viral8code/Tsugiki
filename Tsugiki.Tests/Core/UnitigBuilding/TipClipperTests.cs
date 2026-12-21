using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// TipClipper (読み誤りの短い枝の刈り取り) と、環の継ぎ目に残った短い枝の扱いのテスト
    /// </summary>
    public class TipClipperTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_tip_tests_";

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
        /// 本道の k-mer の出現回数
        /// </summary>
        private const int C_本道の深さ = 20;

        /// <summary>
        /// 誤りの枝の k-mer の出現回数
        /// </summary>
        private const int C_枝の深さ = 3;

        /// <summary>
        /// 枝を出す位置
        /// </summary>
        private const int C_分岐の位置 = 300;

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
        public TipClipperTests()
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
        /// 1 塩基違いで途切れる浅い枝は刈られ、本道が 1 本につながる
        /// </summary>
        [Fact]
        public void 誤りの枝を刈ると本道が1本になる()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 11);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, 15, 0), C_枝の深さ));
            Assert.True(UnitigBuilder.Get_unitig群(l_索引).Count > 1);
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
        }

        /// <summary>
        /// 分岐点へ入ってくる側の枝も刈られる
        /// </summary>
        [Fact]
        public void 入ってくる側の枝も刈る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 12);
            var l_枝 = Util.V_逆相補(Get_外へ出る枝(Util.V_逆相補(l_ゲノム), C_分岐の位置, 15, 0));
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_枝, C_枝の深さ));
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], TipClipper.Get_先端を刈ったunitig群(l_索引));
        }

        /// <summary>
        /// 同じ分岐点から出る 2 本の誤りの枝は、どちらも本道より浅いので両方刈られる
        /// </summary>
        [Fact]
        public void 同じ分岐点の2本の枝を両方刈る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 13);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, 15, 0), C_枝の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, 12, 1), C_枝の深さ + 1));
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], TipClipper.Get_先端を刈ったunitig群(l_索引));
        }

        /// <summary>
        /// 分岐点のまわりの逆向きの写しへ折り返して行き止まる枝は、配列が本道と違っても刈って数える
        /// </summary>
        [Fact]
        public void 折り返しの枝を刈る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 21);
            var l_枝 = Get_折り返しの枝(l_ゲノム, C_分岐の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_枝, C_枝の深さ));
            Assert.Empty(TipClipper.Get_刈る枝(UnitigBuilder.Get_unitig群(l_索引), l_索引).A_刈る枝);
            Assert.Single(TipClipper.Get_折り返しの候補(UnitigBuilder.Get_unitig群(l_索引), l_索引));
            var l_結果 = TipClipper.Get_先端を刈ったunitig群(l_索引, new OriginalDepthMeter(l_索引, []), p_Is多数側を通す: true, out _, out _, out var l_折り返し);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
            Assert.Single(l_折り返し);
        }

        /// <summary>
        /// 本道が枝より先まで続かない所 (ゲノムの端) の折り返しは残す
        /// </summary>
        [Fact]
        public void 端の折り返しは残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 22);
            var l_枝 = Get_折り返しの枝(l_ゲノム, C_ゲノム長 - 8);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_枝, C_枝の深さ));
            Assert.Empty(TipClipper.Get_折り返しの候補(UnitigBuilder.Get_unitig群(l_索引), l_索引));
        }

        /// <summary>
        /// 折り返しの割合は、分岐点から先の短い配列の逆相補がまわりにあるものの割合
        /// </summary>
        [Fact]
        public void 折り返しの割合を数える()
        {
            var l_まわり = Get_乱数配列(60, 23);
            Assert.Equal(1D, TipClipper.Get_折り返しの割合(Util.V_逆相補(l_まわり[10..40]), l_まわり));
            Assert.Equal(0D, TipClipper.Get_折り返しの割合(Get_乱数配列(30, 24), l_まわり));
            Assert.Equal(0D, TipClipper.Get_折り返しの割合("ACGT", l_まわり));
        }

        /// <summary>
        /// 本道と別の配列が長く続く枝 (折り返しやアダプターなど) は浅くても残す
        /// </summary>
        [Fact]
        public void 別の配列が長く続く枝は残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 14);
            var l_枝 = l_ゲノム[(C_分岐の位置 - C_k長 + 1)..C_分岐の位置] + Get_乱数配列(TipClipper.C_配列を問わない延び + 8, 99);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_枝, C_枝の深さ));
            var (l_刈る枝, l_見送った数) = TipClipper.Get_刈る枝(UnitigBuilder.Get_unitig群(l_索引), l_索引);
            Assert.Empty(l_刈る枝);
            Assert.Equal(1, l_見送った数);
        }

        /// <summary>
        /// 分岐点から先が数塩基しかない枝は、配列が違っても刈る
        /// </summary>
        [Fact]
        public void 数塩基の枝は配列を問わず刈る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 15);
            var l_次 = l_ゲノム[C_分岐の位置];
            var l_違う塩基 = Consts.塩基文字.First(x => x != l_次);
            var l_枝 = l_ゲノム[(C_分岐の位置 - C_k長 + 1)..C_分岐の位置] + l_違う塩基 + Get_乱数配列(TipClipper.C_配列を問わない延び - 1, 98);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_枝, C_枝の深さ));
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], TipClipper.Get_先端を刈ったunitig群(l_索引));
        }

        /// <summary>
        /// 分岐点から先が数塩基の枝は、本道の半分より深くても、本道より十分浅ければ刈る (片方の鎖だけに出る決まった読み誤り)
        /// </summary>
        [Fact]
        public void 数塩基の枝は本道の半分より深くても刈る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 27);
            var l_深さ = (int)(C_本道の深さ * 0.7D);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, TipClipper.C_配列を問わない延び, 0), l_深さ));
            Assert.True(l_深さ > TipClipper.C_深さの比 * C_本道の深さ);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], TipClipper.Get_先端を刈ったunitig群(l_索引));
        }

        /// <summary>
        /// 分岐点から先が数塩基の枝でも、本道に近い深さなら残す
        /// </summary>
        [Fact]
        public void 数塩基の枝でも本道に近い深さなら残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 28);
            var l_深さ = (int)(C_本道の深さ * 0.9D);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, TipClipper.C_配列を問わない延び, 0), l_深さ));
            Assert.True(l_深さ > TipClipper.C_短い延びの深さの比 * C_本道の深さ);
            Assert.Empty(TipClipper.Get_刈る枝(UnitigBuilder.Get_unitig群(l_索引), l_索引).A_刈る枝);
        }

        /// <summary>
        /// 分岐点から先が数塩基より長い枝は、本道の半分より深ければ残す
        /// </summary>
        [Fact]
        public void 長めの枝は本道の半分より深ければ残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 29);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, TipClipper.C_配列を問わない延び + 5, 0), (int)(C_本道の深さ * 0.7D)));
            Assert.Empty(TipClipper.Get_刈る枝(UnitigBuilder.Get_unitig群(l_索引), l_索引).A_刈る枝);
        }

        /// <summary>
        /// 本道と同じくらい深い枝は、読み誤りとはみなさず残す
        /// </summary>
        [Fact]
        public void 深い枝は残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 16);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, 15, 0), C_本道の深さ));
            Assert.Empty(TipClipper.Get_刈る枝(UnitigBuilder.Get_unitig群(l_索引), l_索引).A_刈る枝);
        }

        /// <summary>
        /// 2k-1 塩基より長い枝は、行き止まりでも刈らない
        /// </summary>
        [Fact]
        public void 長い枝は残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 17);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (Get_外へ出る枝(l_ゲノム, C_分岐の位置, C_k長 + 5, 0), C_枝の深さ));
            Assert.Empty(TipClipper.Get_刈る枝(UnitigBuilder.Get_unitig群(l_索引), l_索引).A_刈る枝);
        }

        /// <summary>
        /// 枝のない線状のゲノムでは、両端の行き止まりを刈らない
        /// </summary>
        [Fact]
        public void 線状のゲノムの端は残す()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 18);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ));
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], TipClipper.Get_先端を刈ったunitig群(l_索引));
        }

        /// <summary>
        /// 反復の両側に短い行き止まりがあっても、本道と配列が違えば繋げない (反復をまたぐ誤結合を作らない)
        /// </summary>
        [Fact]
        public void 反復の両側の別配列の枝は残す()
        {
            var l_反復 = Get_乱数配列(80, 19);
            var l_ゲノム1 = Get_乱数配列(200, 20) + l_反復 + Get_乱数配列(200, 21);
            var l_ゲノム2 = Get_乱数配列(200, 22) + l_反復 + Get_乱数配列(200, 23);
            var l_枝1 = l_ゲノム1[(200 + 80 - C_k長 + 1)..(200 + 80)] + Get_乱数配列(TipClipper.C_配列を問わない延び + 8, 97);
            using var l_索引 = this.Get_索引((l_ゲノム1, C_本道の深さ), (l_ゲノム2, C_本道の深さ), (l_枝1, C_枝の深さ));
            var l_前 = UnitigBuilder.Get_unitig群(l_索引);
            var l_後 = TipClipper.Get_先端を刈ったunitig群(l_索引);
            Assert.Equal(l_前, l_後);
        }

        /// <summary>
        /// 枝の k-mer から外へ辿ると、k 個以内で行き止まれば短い行き止まり、本道の k-mer からは違う
        /// </summary>
        [Fact]
        public void Is短い行き止まり_枝と本道を見分ける()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 24);
            var l_枝 = Get_外へ出る枝(l_ゲノム, C_分岐の位置, 15, 0);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_枝, C_枝の深さ));
            Assert.True(TipClipper.Is短い行き止まり(l_索引, Util.V_変換_塩基列(l_枝[..C_k長])));
            Assert.False(TipClipper.Is短い行き止まり(l_索引, Util.V_変換_塩基列(l_ゲノム[100..(100 + C_k長)])));
        }

        /// <summary>
        /// 環の継ぎ目に、配列の違う短い枝が残っていて端の積み上がりもなければ、環状と書かずに保留する
        /// </summary>
        [Fact]
        public void 継ぎ目に枝の残る環は保留する()
        {
            var l_本体 = Get_乱数配列(C_ゲノム長, 25);
            var l_環 = l_本体 + l_本体[..(C_k長 - 1)];
            var l_枝 = l_本体[(C_分岐の位置 - C_k長 + 1)..C_分岐の位置] + Get_乱数配列(TipClipper.C_配列を問わない延び + 8, 96);
            using var l_索引 = this.Get_索引((l_環, C_本道の深さ), (l_枝, C_枝の深さ));
            var l_結果 = CircularGenomeResolver.Get_形を決めた配列群(TipClipper.Get_先端を刈ったunitig群(l_索引), l_索引, []);
            var l_環の結果 = Assert.Single(l_結果, x => x.A_配列.Length >= C_ゲノム長);
            Assert.Equal(配列の形.保留, l_環の結果.A_形);
            Assert.True(l_環の結果.A_Is継ぎ目に枝);
            Assert.Equal(C_ゲノム長, l_環の結果.A_配列.Length);
        }

        /// <summary>
        /// 枝のない環は、端の積み上がりがなければ環状と書く
        /// </summary>
        [Fact]
        public void 枝のない環は環状にする()
        {
            var l_本体 = Get_乱数配列(C_ゲノム長, 26);
            using var l_索引 = this.Get_索引((l_本体 + l_本体[..(C_k長 - 1)], C_本道の深さ));
            var l_結果 = CircularGenomeResolver.Get_形を決めた配列群(TipClipper.Get_先端を刈ったunitig群(l_索引), l_索引, []);
            Assert.Equal(配列の形.環状, Assert.Single(l_結果).A_形);
        }

        /// <summary>
        /// 読み誤りの枝が 2 本合流してから本道に入る木は、合流前の枝どうしで比べず、木ごと刈る
        /// </summary>
        [Fact]
        public void 誤りの枝の木をまとめて刈る()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 31);
            var (l_葉1, l_葉2) = Get_木の葉(l_ゲノム, C_分岐の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_葉1, C_枝の深さ), (l_葉2, C_枝の深さ));
            Assert.True(UnitigBuilder.Get_unitig群(l_索引).Count > 3);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], TipClipper.Get_先端を刈ったunitig群(l_索引));
        }

        /// <summary>
        /// 本道が木の葉より手前で行き止まる所 (ゲノムの本当の端の近く) では、木を刈らない
        /// </summary>
        [Fact]
        public void 本道が先で途切れる所の木は刈らない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 32);
            var l_位置 = C_ゲノム長 - 4;
            var l_根 = l_ゲノム[(l_位置 - C_k長 + 1)..l_位置] + Consts.塩基文字.First(x => x != l_ゲノム[l_位置]) + Get_乱数配列(4, 33);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_根 + "A" + Get_乱数配列(4, 34), C_枝の深さ), (l_根 + "C" + Get_乱数配列(4, 35), C_枝の深さ));
            Assert.True(TipClipper.Get_先端を刈ったunitig群(l_索引).Count > 1);
        }

        /// <summary>
        /// 木の節が本道の半分より深ければ (鎖の偏りも分からなければ) 刈らない
        /// </summary>
        [Fact]
        public void 深い木は刈らない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 36);
            var (l_葉1, l_葉2) = Get_木の葉(l_ゲノム, C_分岐の位置);
            using var l_索引 = this.Get_索引((l_ゲノム, C_本道の深さ), (l_葉1, 6), (l_葉2, 6));
            Assert.True(TipClipper.Get_先端を刈ったunitig群(l_索引).Count > 1);
        }

        /// <summary>
        /// 違いが枝の行き止まり側の端から 35 塩基以内に 1〜2 個だけなら、プライマーの違いとみる
        /// </summary>
        [Fact]
        public void Isプライマーの違い_端の近くの違いだけ()
        {
            var l_道 = Get_乱数配列(120, 21);
            var l_枝 = l_道[..100];
            string Get_置き換え(string p_配列, int p_位置) => p_配列[..p_位置] + Consts.塩基文字.First(x => x != p_配列[p_位置]) + p_配列[(p_位置 + 1)..];
            Assert.True(TipClipper.Isプライマーの違い(Get_置き換え(l_枝, 90), l_道, C_k長));
            Assert.True(TipClipper.Isプライマーの違い(Get_置き換え(Get_置き換え(l_枝, 70), 95), l_道, C_k長));
            Assert.False(TipClipper.Isプライマーの違い(Get_置き換え(l_枝, 50), l_道, C_k長));
            Assert.False(TipClipper.Isプライマーの違い(Get_置き換え(Get_置き換え(Get_置き換え(l_枝, 80), 85), 90), l_道, C_k長));
            Assert.False(TipClipper.Isプライマーの違い(l_枝, l_道, C_k長));
            Assert.False(TipClipper.Isプライマーの違い(Get_置き換え(l_枝, 90), l_道[..90], C_k長));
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
        /// 位置 p_位置 の 1 塩基を読み誤り、そこから p_延び 塩基で途切れる枝を作る (分岐点の k-1 塩基を頭に含む)
        /// </summary>
        /// <param name="p_ゲノム">本道</param>
        /// <param name="p_位置">読み誤る位置</param>
        /// <param name="p_延び">分岐点から先の長さ</param>
        /// <param name="p_何番目の別塩基">本道と違う塩基のうち何番目を使うか</param>
        /// <returns>枝の配列</returns>
        private static string Get_外へ出る枝(string p_ゲノム, int p_位置, int p_延び, int p_何番目の別塩基)
        {
            var l_別塩基 = Consts.塩基文字.Where(x => x != p_ゲノム[p_位置]).ElementAt(p_何番目の別塩基);
            return p_ゲノム[(p_位置 - C_k長 + 1)..p_位置] + l_別塩基 + p_ゲノム[(p_位置 + 1)..(p_位置 + p_延び)];
        }

        /// <summary>
        /// 位置 p_位置 で本道を離れ、分岐点のまわりの逆向きの写しへ折り返す枝を作る (分岐点から先は k-1 塩基より短く、本道の k-mer に届かない)
        /// </summary>
        /// <param name="p_ゲノム">本道</param>
        /// <param name="p_位置">本道を離れる位置</param>
        /// <returns>枝の配列</returns>
        private static string Get_折り返しの枝(string p_ゲノム, int p_位置)
        {
            // 先頭が本道と同じ塩基になる写しは分岐を作らないので、ずらして選ぶ
            for (var l_ずれ = 0; ; l_ずれ++)
            {
                var l_先 = Util.V_逆相補(p_ゲノム[(p_位置 - 12 + l_ずれ)..Math.Min(p_ゲノム.Length, p_位置 + 6 + l_ずれ)]);
                if (l_先[0] != p_ゲノム[p_位置])
                {
                    return p_ゲノム[(p_位置 - C_k長 + 1)..p_位置] + l_先;
                }
            }
        }

        /// <summary>
        /// 位置 p_位置 で読み誤って本道を離れ、4 塩基先でさらに 2 通りに読み誤って分かれる木の、2 本の葉 (根を含む) を作る
        /// </summary>
        /// <param name="p_ゲノム">本道</param>
        /// <param name="p_位置">最初に読み誤る位置</param>
        /// <returns>2 本の葉</returns>
        private static (string A_葉1, string A_葉2) Get_木の葉(string p_ゲノム, int p_位置)
        {
            var l_根 = p_ゲノム[(p_位置 - C_k長 + 1)..p_位置] + Consts.塩基文字.First(x => x != p_ゲノム[p_位置]) + p_ゲノム[(p_位置 + 1)..(p_位置 + 5)];
            var l_別 = Consts.塩基文字.Where(x => x != p_ゲノム[p_位置 + 5]).ToArray();
            return (l_根 + l_別[0] + p_ゲノム[(p_位置 + 6)..(p_位置 + 10)], l_根 + l_別[1] + p_ゲノム[(p_位置 + 6)..(p_位置 + 12)]);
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
