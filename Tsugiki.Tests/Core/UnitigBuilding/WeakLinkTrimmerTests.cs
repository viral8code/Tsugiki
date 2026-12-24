using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// WeakLinkTrimmer (分岐で隣の道よりずっと浅い短い枝を外す) のテスト
    /// </summary>
    public class WeakLinkTrimmerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_weak_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 31;

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 1_000;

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
        public WeakLinkTrimmerTests()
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
        /// 本道の離れた 2 か所を渡る枝は、本道の 5% 以下なら外して本道が 1 本になり、超えれば外さない
        /// </summary>
        /// <param name="p_枝の深さ">枝の深さ</param>
        /// <param name="p_本道の深さ">本道の深さ</param>
        /// <param name="p_外す">外すか</param>
        [Theory]
        [InlineData(5, 100, true)]
        [InlineData(6, 100, false)]
        [InlineData(1, 39, false)]
        [InlineData(2, 40, true)]
        public void V_外す_離れた所を渡る枝(int p_枝の深さ, int p_本道の深さ, bool p_外す)
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 71);
            var l_渡り = l_ゲノム[270..300] + l_ゲノム[700..730];
            using var l_索引 = this.Get_索引((l_ゲノム, p_本道の深さ), (l_渡り, p_枝の深さ));
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.True(l_unitig群.Count > 1);
            Assert.Equal(p_外す, WeakLinkTrimmer.V_外す(ref l_unitig群, l_索引, new OriginalDepthMeter(l_索引, [])) > 0);
            Assert.Equal(p_外す, l_unitig群.Count == 1);
            if (p_外す)
            {
                Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_unitig群);
            }
        }

        /// <summary>
        /// 途中で分かれて 2 本続く浅い渡りも、回を重ねて外す
        /// </summary>
        [Fact]
        public void V_外す_続く浅い渡り()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 72);
            var l_間 = Get_乱数配列(50, 73);
            using var l_索引 = this.Get_索引((l_ゲノム, 100), (l_ゲノム[270..300] + l_間 + l_ゲノム[700..730], 3), (l_ゲノム[470..500] + l_間[20..] + l_ゲノム[850..880], 2));
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.True(l_unitig群.Count > 4);
            _ = WeakLinkTrimmer.V_外す(ref l_unitig群, l_索引, new OriginalDepthMeter(l_索引, []));
            Assert.Contains(UnitigBuilder.Get_正規向き(l_ゲノム), l_unitig群);
        }

        /// <summary>
        /// 単純な泡の浅い枝は、少数派の違いの処理に任せて外さない
        /// </summary>
        [Fact]
        public void V_外す_泡の枝は外さない()
        {
            var l_ゲノム = Get_乱数配列(C_ゲノム長, 74);
            var l_違い = l_ゲノム[470..500] + (l_ゲノム[500] == 'A' ? 'C' : 'A') + l_ゲノム[501..531];
            using var l_索引 = this.Get_索引((l_ゲノム, 100), (l_違い, 3));
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.Equal(4, l_unitig群.Count);
            Assert.Equal(0, WeakLinkTrimmer.V_外す(ref l_unitig群, l_索引, new OriginalDepthMeter(l_索引, [])));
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
        /// 配列ごとに決めた回数だけ k-mer を数えた索引を作る
        /// </summary>
        private TrustedKmerIndex Get_索引(params (string A_配列, int A_回数)[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, C_k長);
            foreach (var (l_配列, l_回数) in p_配列群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_位置 = 0; l_位置 + C_k長 <= l_塩基列.Length; l_位置++)
                {
                    for (var l_回 = 0; l_回 < l_回数; l_回++)
                    {
                        l_索引.V_登録(l_塩基列.AsSpan(l_位置, C_k長));
                    }
                }
            }

            l_索引.V_適用_カットオフ(1UL);
            return l_索引;
        }

        #endregion
    }
}
