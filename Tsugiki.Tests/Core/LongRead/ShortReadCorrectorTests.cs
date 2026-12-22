using Tsugiki.Cores.LongRead;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 短いリードで塩基を直す処理のテスト (模擬の短いリードを使う)
    /// </summary>
    public class ShortReadCorrectorTests
    {
        #region 定数

        /// <summary>
        /// 模擬のゲノムの長さ
        /// </summary>
        private const int C_ゲノムの長さ = 6000;

        /// <summary>
        /// 模擬の短いリードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 模擬の短いリードの誤り率 (置換だけ)
        /// </summary>
        private const double C_誤り率 = 0.002D;

        #endregion

        #region 公開メソッド

        [Fact]
        public void 置換と連続や反復の欠けと余分な塩基を直す()
        {
            var l_ゲノム = Get_反復を入れたゲノム(31);
            var l_誤り = l_ゲノム;
            // 後ろから順に誤りを入れる (前の位置がずれないように)
            l_誤り = l_誤り.Insert(5000, "G");
            l_誤り = l_誤り.Remove(4000, 2); // 2 塩基の反復の 1 単位の欠け
            l_誤り = l_誤り.Remove(3000, 1); // 同じ塩基の連続の欠け
            l_誤り = Get_置換した配列(l_誤り, 2000);
            l_誤り = Get_置換した配列(l_誤り, 1004);
            l_誤り = Get_置換した配列(l_誤り, 1000);

            var l_結果 = Get_直した(new 形を決めた配列(l_誤り, 配列の形.線状), Get_リード群(l_ゲノム, 2000, 32, p_Is環: false));

            Assert.Equal(l_ゲノム, l_結果.A_配列);
        }

        [Fact]
        public void 環は継ぎ目の近くの誤りも直す()
        {
            var l_ゲノム = Get_反復を入れたゲノム(33);
            var l_誤り = Get_置換した配列(Get_置換した配列(l_ゲノム, 2), l_ゲノム.Length - 3);

            var l_結果 = Get_直した(new 形を決めた配列(l_誤り, 配列の形.環状), Get_リード群(l_ゲノム, 2000, 34, p_Is環: true));

            Assert.Equal(l_ゲノム, l_結果.A_配列);
        }

        // 配列の塩基を持つリードと、別の塩基を持つリードの本数
        [Theory]
        [InlineData(1000, 1000, false)]
        [InlineData(600, 1400, false)]
        [InlineData(200, 1800, false)]
        [InlineData(30, 1970, true)]
        public void 短いリードが割れている所は直さない(int p_今の本数, int p_別の本数, bool p_Is直す)
        {
            var l_ゲノム = Get_反復を入れたゲノム(35);
            var l_別 = Get_置換した配列(l_ゲノム, 2500);
            var l_リード群 = Get_リード群(l_ゲノム, p_今の本数, 36, p_Is環: false).Concat(Get_リード群(l_別, p_別の本数, 37, p_Is環: false));

            var l_結果 = Get_直した(new 形を決めた配列(l_ゲノム, 配列の形.線状), l_リード群);

            Assert.Equal(p_Is直す ? l_別 : l_ゲノム, l_結果.A_配列);
        }

        [Fact]
        public void 少数側と混入の配列は変えず_少数側の位置は親の直しの分だけずらす()
        {
            var l_ゲノム = Get_反復を入れたゲノム(38);
            var l_混入 = Get_反復を入れたゲノム(39);
            var l_親 = new 形を決めた配列(l_ゲノム.Remove(3000, 1), 配列の形.線状);
            var l_汚れ = new 形を決めた配列(Get_置換した配列(l_混入, 1000), 配列の形.線状) { A_混入 = new 混入の判定(2, 0.05D, true, false) };
            var l_少数側 = new 形を決めた配列(Get_置換した配列(l_ゲノム[3900..4100], 100), 配列の形.断片)
            {
                A_少数側 = new 少数側の印(1, 4000, 0.3D, 泡の種類.置換),
            };
            var l_リード群 = Get_リード群(l_ゲノム, 2000, 40, p_Is環: false).Concat(Get_リード群(l_混入, 2000, 41, p_Is環: false));

            var l_結果 = ShortReadCorrector.Get_直した配列群([l_親, l_汚れ, l_少数側], l_リード群, 2);

            Assert.Equal(l_ゲノム, l_結果[0].A_配列);
            Assert.Equal(l_汚れ.A_配列, l_結果[1].A_配列);
            Assert.Equal(l_少数側.A_配列, l_結果[2].A_配列);
            Assert.Equal(4001, l_結果[2].A_少数側!.A_位置);
        }

        [Fact]
        public void 長いリードで株の違いが見つかった所は短いリードが偏っていても直さない()
        {
            var l_ゲノム = Get_反復を入れたゲノム(44);
            var l_別 = Get_置換した配列(Get_置換した配列(l_ゲノム, 1500), 4500);
            var l_誤り = Get_置換した配列(l_ゲノム.Remove(3000, 1), 5500);
            // 株の違う位置は直す前の配列の上の位置 (4500 は、手前の欠けた 1 塩基の分だけ前にある)
            var l_親 = new 形を決めた配列(l_誤り, 配列の形.線状) { A_株の違う位置群 = [1500, 4499] };

            var l_結果 = Get_直した(l_親, Get_リード群(l_別, 2000, 45, p_Is環: false));

            Assert.Equal(l_ゲノム, l_結果.A_配列);
        }

        [Fact]
        public void 短いリードがない所は変えない()
        {
            var l_ゲノム = Get_反復を入れたゲノム(42);
            var l_誤り = Get_置換した配列(Get_置換した配列(l_ゲノム, 500), 5000);

            var l_結果 = Get_直した(new 形を決めた配列(l_誤り, 配列の形.線状), Get_リード群(l_ゲノム[..3000], 1000, 43, p_Is環: false));

            Assert.Equal(Get_置換した配列(l_ゲノム, 5000), l_結果.A_配列);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 本の配列を直した結果
        /// </summary>
        /// <param name="p_配列">直す配列</param>
        /// <param name="p_リード群">短いリード</param>
        /// <returns>直した配列</returns>
        private static 形を決めた配列 Get_直した(形を決めた配列 p_配列, IEnumerable<string> p_リード群)
        {
            return Assert.Single(ShortReadCorrector.Get_直した配列群([p_配列], p_リード群, 2));
        }

        /// <summary>
        /// 3,000 に同じ塩基の連続、4,000 に 2 塩基の反復を入れた乱数のゲノム
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <returns>ゲノム</returns>
        private static string Get_反復を入れたゲノム(int p_種)
        {
            var l_乱数 = new Random(p_種);
            var l_塩基群 = Enumerable.Range(0, C_ゲノムの長さ).Select(_ => "ACGT"[l_乱数.Next(4)]).ToArray();
            "CAAAAAAAG".CopyTo(0, l_塩基群, 2999, 9);
            "GTCTCTCTCTCA".CopyTo(0, l_塩基群, 3999, 12);
            return new string(l_塩基群);
        }

        /// <summary>
        /// 1 塩基を置き換えた配列
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">置き換える位置</param>
        /// <returns>置き換えた配列</returns>
        private static string Get_置換した配列(string p_配列, int p_位置)
        {
            var l_塩基群 = p_配列.ToCharArray();
            l_塩基群[p_位置] = "ACGT"[("ACGT".IndexOf(l_塩基群[p_位置]) + 1) % 4];
            return new string(l_塩基群);
        }

        /// <summary>
        /// 両鎖の短いリード
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_本数">本数</param>
        /// <param name="p_種">乱数の種</param>
        /// <param name="p_Is環">継ぎ目を跨ぐか</param>
        /// <returns>リード</returns>
        private static List<string> Get_リード群(string p_ゲノム, int p_本数, int p_種, bool p_Is環)
        {
            var l_乱数 = new Random(p_種);
            var l_元 = p_Is環 ? p_ゲノム + p_ゲノム[..C_リード長] : p_ゲノム;
            List<string> l_結果 = [];
            for (var l_番 = 0; l_番 < p_本数; l_番++)
            {
                var l_塩基群 = l_元.Substring(l_乱数.Next(l_元.Length - C_リード長 + 1), C_リード長).ToCharArray();
                for (var l_位置 = 0; l_位置 < l_塩基群.Length; l_位置++)
                {
                    if (l_乱数.NextDouble() < C_誤り率)
                    {
                        l_塩基群[l_位置] = "ACGT"[l_乱数.Next(4)];
                    }
                }

                var l_片 = new string(l_塩基群);
                l_結果.Add(l_番 % 2 == 0 ? l_片 : LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(l_片))));
            }

            return l_結果;
        }

        #endregion
    }
}
