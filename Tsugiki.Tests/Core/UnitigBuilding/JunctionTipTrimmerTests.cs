using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// JunctionTipTrimmer (先が別の所の写しの行き止まりの枝を刈る) のテスト
    /// </summary>
    public class JunctionTipTrimmerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_junction_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 31;

        /// <summary>
        /// 本道の深さ
        /// </summary>
        private const int C_本道の深さ = 30;

        /// <summary>
        /// 枝の深さ
        /// </summary>
        private const int C_枝の深さ = 20;

        /// <summary>
        /// 枝の付く位置
        /// </summary>
        private const int C_分岐の位置 = 600;

        /// <summary>
        /// 枝の、分岐点から先の長さ
        /// </summary>
        private const int C_先の長さ = 25;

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
        public JunctionTipTrimmerTests()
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
        /// 先が遠くの写し (同じ向きでも逆向きでも) の枝は、本道の半分より深くても刈って、本道が 1 本になる
        /// </summary>
        /// <param name="p_Is逆">写しが逆向きか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_刈る_遠くの写しの枝を刈る(bool p_Is逆)
        {
            var l_ゲノム = Get_乱数配列(1_000, 31);
            var l_先 = Get_先(l_ゲノム, p_Is逆 ? Util.V_逆相補(l_ゲノム) : l_ゲノム, 100);
            Assert.Equal(1, this.Get_刈った数(l_ゲノム, l_先, C_枝の深さ, out var l_unitig群));
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_unitig群);
        }

        /// <summary>
        /// 先がどこの写しでもない枝は刈らない
        /// </summary>
        [Fact]
        public void V_刈る_写しでなければ刈らない()
        {
            var l_ゲノム = Get_乱数配列(1_000, 32);
            Assert.Equal(0, this.Get_刈った数(l_ゲノム, Get_先(l_ゲノム, Get_乱数配列(200, 33), 100), C_枝の深さ, out _));
        }

        /// <summary>
        /// 先が別の配列の頭と重なるだけの枝は、本物の続きが切れたものかもしれないので刈らない。頭から k-1 塩基以上入った所の写しなら刈る
        /// </summary>
        /// <param name="p_位置">写しの始まりの、別の配列の頭からの位置</param>
        /// <param name="p_刈る数">刈る枝の数</param>
        [Theory]
        [InlineData(0, 0)]
        [InlineData(20, 0)]
        [InlineData(60, 1)]
        public void V_刈る_別の配列の頭なら刈らない(int p_位置, int p_刈る数)
        {
            var l_ゲノム = Get_乱数配列(1_000, 34);
            var l_別の配列 = Get_乱数配列(300, 35);
            Assert.Equal(p_刈る数, this.Get_刈った数(l_ゲノム, Get_先(l_ゲノム, l_別の配列, p_位置), C_枝の深さ, out _, (l_別の配列, C_本道の深さ)));
        }

        /// <summary>
        /// 枝が本道と同じかそれより深ければ刈らない
        /// </summary>
        [Fact]
        public void V_刈る_枝が浅くなければ刈らない()
        {
            var l_ゲノム = Get_乱数配列(1_000, 36);
            Assert.Equal(0, this.Get_刈った数(l_ゲノム, Get_先(l_ゲノム, l_ゲノム, 100), C_本道の深さ, out _));
        }

        /// <summary>
        /// アンプリコンでは、分岐点から先が 35 塩基以下の行き止まりの枝を、本道より深くても、写しがなくても刈る (それより長ければ今までどおり)
        /// </summary>
        /// <param name="p_長さ">分岐点から先の長さ</param>
        /// <param name="p_Isアンプリコン">アンプリコンか</param>
        /// <param name="p_刈る数">刈る枝の数</param>
        [Theory]
        [InlineData(29, true, 1)]
        [InlineData(36, true, 0)]
        [InlineData(29, false, 0)]
        public void V_刈る_プライマーの長さの枝(int p_長さ, bool p_Isアンプリコン, int p_刈る数)
        {
            var l_ゲノム = Get_乱数配列(1_000, 42);
            var l_先 = (l_ゲノム[C_分岐の位置] == 'A' ? "C" : "A") + Get_乱数配列(p_長さ - 1, 43);
            Assert.Equal(p_刈る数, this.Get_刈った数(l_ゲノム, l_先, C_本道の深さ + 10, out _, p_Isアンプリコン));
        }

        /// <summary>
        /// 本道と置換だけが違う枝は、ここでは刈らない
        /// </summary>
        [Fact]
        public void V_刈る_置換だけの枝は刈らない()
        {
            var l_ゲノム = Get_乱数配列(1_000, 37);
            var l_違う塩基 = l_ゲノム[C_分岐の位置] == 'A' ? 'C' : 'A';
            Assert.Equal(0, this.Get_刈った数(l_ゲノム, l_違う塩基 + l_ゲノム.Substring(C_分岐の位置 + 1, 40), 5, out _));
        }

        /// <summary>
        /// 本道のすぐ先へ飛ぶ枝 (欠失の形) は、割合が 25% までなら刈り、超えれば本物の少数派かもしれないので刈らない
        /// </summary>
        /// <param name="p_枝の深さ">枝の深さ (本道は 30)</param>
        /// <param name="p_刈る数">刈る枝の数</param>
        [Theory]
        [InlineData(10, 1)]
        [InlineData(12, 0)]
        public void V_刈る_近くへ飛ぶ枝は割合で決める(int p_枝の深さ, int p_刈る数)
        {
            var l_ゲノム = Get_乱数配列(1_000, 38);
            Assert.Equal(p_刈る数, this.Get_刈った数(l_ゲノム, Get_先(l_ゲノム, l_ゲノム, C_分岐の位置 + 20), p_枝の深さ, out _));
        }

        /// <summary>
        /// 本道が枝より先まで続かなければ刈らない
        /// </summary>
        [Fact]
        public void V_刈る_本道が短ければ刈らない()
        {
            var l_ゲノム = Get_乱数配列(C_分岐の位置 + C_先の長さ + 20, 39);
            Assert.Equal(0, this.Get_刈った数(l_ゲノム, Get_先(l_ゲノム, l_ゲノム, 100), C_枝の深さ, out _));
        }

        /// <summary>
        /// 写しの所は、途中に 1 塩基のずれがあっても 1 か所とみる
        /// </summary>
        [Fact]
        public void Get_写しの所_少しのずれは同じ所()
        {
            var l_相手 = Get_乱数配列(300, 40);
            var l_先 = l_相手[100..150] + l_相手[151..200];
            var l_所 = JunctionTipTrimmer.Get_写しの所([l_先, Get_乱数配列(60, 41)], [l_相手]);
            Assert.Equal([100, 101], l_所[0].Order());
            Assert.Empty(l_所[1]);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 写しの元の p_位置 から先で、本道の続きと 1 塩基目が違う所の写し (1 塩基目が同じだと分岐の位置がずれる)
        /// </summary>
        private static string Get_先(string p_ゲノム, string p_元, int p_位置)
        {
            var l_位置 = Enumerable.Range(p_位置, 10).First(x => p_元[x] != p_ゲノム[C_分岐の位置]);
            return p_元.Substring(l_位置, C_先の長さ);
        }

        /// <summary>
        /// ゲノムの C_分岐の位置 に枝を付けた索引で刈り、刈った枝の数と、残った unitig を返す
        /// </summary>
        private int Get_刈った数(string p_ゲノム, string p_先, int p_枝の深さ, out List<string> p_unitig群, params (string A_配列, int A_深さ)[] p_ほか)
        {
            return this.Get_刈った数(p_ゲノム, p_先, p_枝の深さ, out p_unitig群, p_Isアンプリコン: false, p_ほか);
        }

        /// <summary>
        /// ゲノムの C_分岐の位置 に枝を付けた索引で刈り、刈った枝の数と、残った unitig を返す (アンプリコンかを選ぶ)
        /// </summary>
        private int Get_刈った数(string p_ゲノム, string p_先, int p_枝の深さ, out List<string> p_unitig群, bool p_Isアンプリコン, params (string A_配列, int A_深さ)[] p_ほか)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, C_k長);
            foreach (var (l_配列, l_深さ) in p_ほか.Prepend((p_ゲノム[(C_分岐の位置 - C_k長 + 1)..C_分岐の位置] + p_先, p_枝の深さ)).Prepend((p_ゲノム, C_本道の深さ)))
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_位置 = 0; l_位置 + C_k長 <= l_塩基列.Length; l_位置++)
                {
                    for (var l_回 = 0; l_回 < l_深さ; l_回++)
                    {
                        l_索引.V_登録(l_塩基列.AsSpan(l_位置, C_k長));
                    }
                }
            }

            l_索引.V_適用_カットオフ(1UL);
            p_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            return JunctionTipTrimmer.V_刈る(ref p_unitig群, l_索引, new OriginalDepthMeter(l_索引, []), p_Isアンプリコン).Count;
        }

        #endregion
    }
}
