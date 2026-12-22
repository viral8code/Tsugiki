using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 少数派の株の長い枝と小片を本道の写しとして見分ける MinorFragmentTrimmer のテスト
    /// </summary>
    public class MinorFragmentTrimmerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), "tsugiki_fragment_tests_" + Guid.NewGuid().ToString("N"));

        #endregion

        #region 後始末

        /// <summary>
        /// 一時ディレクトリを消す
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, true);
            }

            GC.SuppressFinalize(this);
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 本道の写しで浅い長い行き止まりの枝 (置換 6 つ) と、欠失 1 つと置換 1 つの写しの断片を控えへ移し、本道を 1 本に繋ぐ。深い枝は移さない
        /// </summary>
        /// <param name="p_枝の回数">枝の k-mer の出現回数 (本道は 100)</param>
        /// <param name="p_移す">移すか</param>
        [Theory]
        [InlineData(20UL, true)]
        [InlineData(60UL, false)]
        public void 少数派の長い枝と小片を控えへ移す(ulong p_枝の回数, bool p_移す)
        {
            var l_本道 = Get_乱数配列(600, 2);
            // 枝: 本道の 200 から分かれて 2k-1 塩基より長く延び、行き止まる (20 塩基ごとの置換 6 つ。どの k-mer も違いを含む)
            var l_枝 = l_本道.Substring(180, 140);
            for (var l_位置 = 20; l_位置 <= 120; l_位置 += 20)
            {
                l_枝 = Get_置換(l_枝, l_位置);
            }

            // 小片: 本道の 400 からの写しで、欠失 1 つと置換 1 つ (どの k-mer も違いを含む)
            var l_小片 = Get_置換(l_本道.Substring(400, 60).Remove(18, 2), 38);
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = C_k長, A_スレッド数 = 1 };
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, C_k長);
            V_登録(l_索引, l_本道, 100);
            V_登録(l_索引, l_枝, p_枝の回数);
            V_登録(l_索引, l_小片, 20);
            l_索引.V_適用_カットオフ(10UL, 2UL);
            Assert.True(UnitigBuilder.Get_unitig群(l_索引).Count > 2);

            // 小片は、k-1 塩基の重なりで本道に繋がる所で 2 本の短い枝に分かれる (どちらも枝として移す)
            var (l_枝の数, _) = MinorFragmentTrimmer.V_控えへ移す(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, []));
            Assert.Equal(p_移す ? 3 : 2, l_枝の数);
            var l_残り = UnitigBuilder.Get_unitig群(l_索引);
            if (p_移す)
            {
                var l_1本 = Assert.Single(l_残り);
                Assert.True(l_1本 == l_本道 || l_1本 == Util.V_逆相補(l_本道));
            }
            else
            {
                Assert.Equal(3, l_残り.Count);
            }
        }

        /// <summary>
        /// 違いの間の k-mer だけが残ってどこにも繋がらない小片を、本道に並べて控えへ移す
        /// </summary>
        [Fact]
        public void どこにも繋がらない小片を控えへ移す()
        {
            // 小片の両端の k-1 塩基も違いを含み、どの k-mer も違いを含むよう、k-1 塩基おきに置換を置く (違いが長さの 20 分の 1 までに収まるよう長い k で)
            const int l_k長 = 41;
            var l_本道 = Get_乱数配列(600, 3);
            var l_小片 = l_本道.Substring(300, 2 * l_k長);
            foreach (var l_位置 in new[] { 0, l_k長 - 1, (2 * l_k長) - 2, (2 * l_k長) - 1, })
            {
                l_小片 = Get_置換(l_小片, l_位置);
            }

            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = l_k長, A_スレッド数 = 1 };
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, l_k長);
            V_登録(l_索引, l_本道, 100, l_k長);
            V_登録(l_索引, l_小片, 20, l_k長);
            l_索引.V_適用_カットオフ(10UL, 2UL);
            Assert.Equal(2, UnitigBuilder.Get_unitig群(l_索引).Count);

            Assert.Equal((0, 1), MinorFragmentTrimmer.V_控えへ移す(UnitigBuilder.Get_unitig群(l_索引), l_索引, new OriginalDepthMeter(l_索引, [])));
            _ = Assert.Single(UnitigBuilder.Get_unitig群(l_索引));
        }

        /// <summary>
        /// 置換と挿入・欠失 (長さによらず 1 つ) を数え、断片の 20 塩基ごとに 1 つまでなら写しとみて、並んだ本道の範囲を返す
        /// </summary>
        [Fact]
        public void 写しの所を並べる()
        {
            var l_本道 = Get_乱数配列(140, 1);
            var l_断片 = l_本道.Substring(20, 100);

            // 違いがなければ写しとみない (本道そのもの)
            Assert.Null(MinorFragmentTrimmer.Get_写しの所(l_断片, l_本道, p_Is頭も自由: true));

            // 置換 2 つと 3 塩基の欠失 (違い 3 つ) は、頭を自由にして本道の 20 から並ぶ
            var l_違う断片 = Get_置換(Get_置換(l_断片, 10), 70).Remove(40, 3);
            Assert.Equal((20, 120), MinorFragmentTrimmer.Get_写しの所(l_違う断片, l_本道, p_Is頭も自由: true));

            // 2 塩基の挿入
            Assert.Equal((20, 120), MinorFragmentTrimmer.Get_写しの所(l_断片.Insert(50, "AC"), l_本道, p_Is頭も自由: true));

            // 頭を自由にしないときは窓の頭から並べる (窓の終わりは自由)
            Assert.Equal((0, 100), MinorFragmentTrimmer.Get_写しの所(Get_置換(l_断片, 30), l_本道[20..], p_Is頭も自由: false));

            // 違いが 20 塩基ごとに 1 つを超えるなら写しとみない
            var l_多い = l_断片;
            for (var l_位置 = 5; l_位置 < 100; l_位置 += 15)
            {
                l_多い = Get_置換(l_多い, l_位置);
            }

            Assert.Null(MinorFragmentTrimmer.Get_写しの所(l_多い, l_本道, p_Is頭も自由: true));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の k-mer を決めた回数だけ索引に数える
        /// </summary>
        /// <param name="p_索引">索引</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_回数">回数</param>
        /// <param name="p_k長">k 長</param>
        private static void V_登録(TrustedKmerIndex p_索引, string p_配列, ulong p_回数, int p_k長 = C_k長)
        {
            var l_塩基列 = Util.V_変換_塩基列(p_配列);
            for (var l_回 = 0UL; l_回 < p_回数; l_回++)
            {
                for (var l_位置 = 0; l_位置 + p_k長 <= l_塩基列.Length; l_位置++)
                {
                    p_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                }
            }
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
