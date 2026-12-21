using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// GapJoiner (k-1 塩基より短い重なりで途切れた行き止まりどうしを繋ぐ) のテスト
    /// </summary>
    public class GapJoinerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_項目_作業ディレクトリ = "tsugiki_gap_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k 長 (重なりの下限 30 より 2 以上大きい)
        /// </summary>
        private const int C_k長 = 41;

        /// <summary>
        /// k-mer の出現回数
        /// </summary>
        private const int C_深さ = 10;

        /// <summary>
        /// 切れ目の位置
        /// </summary>
        private const int C_切れ目 = 500;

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
        public GapJoinerTests()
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
        /// k-1 塩基より短く 30 塩基以上重なる 2 本は、継ぎ目の k-mer を足して 1 本に繋がる
        /// </summary>
        [Fact]
        public void V_繋ぐ_重なる2本が1本になる()
        {
            var l_ゲノム = Get_乱数配列(1_000, 7);
            using var l_索引 = this.Get_索引(l_ゲノム[..C_切れ目], l_ゲノム[(C_切れ目 - 35)..]);
            var l_継ぎ目 = GapJoiner.Get_継ぎ目(UnitigBuilder.Get_unitig群(l_索引), l_索引);
            Assert.Single(l_継ぎ目);
            Assert.All(l_継ぎ目, x => Assert.Equal(35, x.A_重なり));
            Assert.Equal(1, GapJoiner.V_繋ぐ(l_索引, l_継ぎ目));
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_ゲノム)], l_unitig群);
        }

        /// <summary>
        /// 重なりが 30 塩基に満たなければ繋がない
        /// </summary>
        [Fact]
        public void Get_継ぎ目_重なりが短いと繋がない()
        {
            var l_ゲノム = Get_乱数配列(1_000, 8);
            using var l_索引 = this.Get_索引(l_ゲノム[..C_切れ目], l_ゲノム[(C_切れ目 - 25)..]);
            Assert.Empty(GapJoiner.Get_継ぎ目(UnitigBuilder.Get_unitig群(l_索引), l_索引));
        }

        /// <summary>
        /// 同じ配列の末尾と先頭が重なっても (短い末端反復)、環には閉じない
        /// </summary>
        [Fact]
        public void Get_継ぎ目_同じ配列の両端は繋がない()
        {
            var l_中 = Get_乱数配列(800, 9);
            var l_反復 = Get_乱数配列(35, 10);
            using var l_索引 = this.Get_索引(l_反復 + l_中 + l_反復);
            Assert.Empty(GapJoiner.Get_継ぎ目(UnitigBuilder.Get_unitig群(l_索引), l_索引));
        }

        /// <summary>
        /// 行き止まりの末尾に重なる始まりが 2 つあれば、どちらとも繋がない
        /// </summary>
        [Fact]
        public void Get_継ぎ目_相手が2つなら繋がない()
        {
            var l_ゲノム = Get_乱数配列(1_000, 11);
            var l_重なり = l_ゲノム[(C_切れ目 - 35)..C_切れ目];
            using var l_索引 = this.Get_索引(l_ゲノム[..C_切れ目], l_ゲノム[(C_切れ目 - 35)..], l_重なり + Get_乱数配列(400, 12));
            Assert.Empty(GapJoiner.Get_継ぎ目(UnitigBuilder.Get_unitig群(l_索引), l_索引));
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
        /// 配列ごとに k-mer を数えた索引を作る (カットオフ 2)
        /// </summary>
        /// <param name="p_配列群">配列</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex Get_索引(params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            var l_索引 = new TrustedKmerIndex(l_作業, C_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_塩基列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_位置 = 0; l_位置 + C_k長 <= l_塩基列.Length; l_位置++)
                {
                    for (var l_回 = 0; l_回 < C_深さ; l_回++)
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
