using Tsugiki.Cores.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// TerminalRepeatDepthDetector (深さの段差から末端反復を探す) のテスト
    /// </summary>
    public class TerminalRepeatDepthDetectorTests
    {
        #region 定数

        /// <summary>
        /// 環の周長
        /// </summary>
        private const int C_周長 = 20_000;

        /// <summary>
        /// 1 塩基あたりのリードの始まりの平均
        /// </summary>
        private const double C_密度 = 2D;

        /// <summary>
        /// 末端反復の長さ
        /// </summary>
        private const int C_反復長 = 3_000;

        /// <summary>
        /// 末端反復の始まり
        /// </summary>
        private const int C_反復の始まり = 12_000;

        /// <summary>
        /// 端の位置として許すずれ (塩基)
        /// </summary>
        private const int C_許すずれ = 300;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 11;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 深さが平らなら末端反復を見つけない
        /// </summary>
        [Fact]
        public void Get_末端反復_平らならなし()
        {
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([])).A_始まり);
        }

        /// <summary>
        /// 深さが 2 倍の区間を末端反復として見つける
        /// </summary>
        [Fact]
        public void Get_末端反復_2倍の区間を見つける()
        {
            var l_結果 = TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([(C_反復の始まり, C_反復長, 2D)]));

            Assert.NotNull(l_結果.A_始まり);
            Assert.InRange(l_結果.A_始まり!.Value, C_反復の始まり - C_許すずれ, C_反復の始まり + C_許すずれ);
            Assert.InRange(l_結果.A_長さ, C_反復長 - (2 * C_許すずれ), C_反復長 + (2 * C_許すずれ));
        }

        /// <summary>
        /// 環の継ぎ目を跨ぐ区間も見つける
        /// </summary>
        [Fact]
        public void Get_末端反復_継ぎ目を跨ぐ区間も見つける()
        {
            const int l_始まり = C_周長 - 1_500;
            var l_結果 = TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([(l_始まり, C_反復長, 2D)]));

            Assert.NotNull(l_結果.A_始まり);
            Assert.InRange(l_結果.A_始まり!.Value, l_始まり - C_許すずれ, l_始まり + C_許すずれ);
            Assert.InRange(l_結果.A_長さ, C_反復長 - (2 * C_許すずれ), C_反復長 + (2 * C_許すずれ));
        }

        /// <summary>
        /// 短い区間 (深さでは見分けられない長さ) は見ない
        /// </summary>
        [Fact]
        public void Get_末端反復_短い区間は見ない()
        {
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([(C_反復の始まり, 600, 2D)])).A_始まり);
        }

        /// <summary>
        /// 2 倍に届かない盛り上がりは見ない
        /// </summary>
        [Fact]
        public void Get_末端反復_弱い盛り上がりは見ない()
        {
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([(C_反復の始まり, C_反復長, 1.3D)])).A_始まり);
        }

        /// <summary>
        /// 2 倍の区間が 2 か所あれば、どちらとも決めない
        /// </summary>
        [Fact]
        public void Get_末端反復_2か所あれば見ない()
        {
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([(2_000, C_反復長, 2D), (C_反復の始まり, C_反復長, 2D)])).A_始まり);
        }

        /// <summary>
        /// 環の 1/4 を超える区間は末端反復とみなさない
        /// </summary>
        [Fact]
        public void Get_末端反復_長すぎる区間は見ない()
        {
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(Get_始まり([(C_反復の始まり, 7_000, 2D)])).A_始まり);
        }

        /// <summary>
        /// 窓ごとの深さのばらつきが大きいライブラリでは段差を信じない
        /// </summary>
        [Fact]
        public void Get_末端反復_ばらつきが大きければ見ない()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_倍率 = Enumerable.Range(0, C_周長 / 500).Select(_ => 0.3D + (1.4D * l_乱数.NextDouble())).ToArray();
            var l_始まり = Get_始まり([(C_反復の始まり, C_反復長, 2D)], x => l_倍率[x / 500]);
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(l_始まり).A_始まり);
        }

        /// <summary>
        /// 始まりのない環では探さない
        /// </summary>
        [Fact]
        public void Get_末端反復_始まりがなければなし()
        {
            Assert.Null(TerminalRepeatDepthDetector.Get_末端反復(new long[C_周長]).A_始まり);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 位置ごとのリードの始まりを、区間ごとの倍率をかけたポアソン分布で作る
        /// </summary>
        /// <param name="p_区間群">深さを上げる区間 (始まり、長さ、倍率)。周長を跨いでよい</param>
        /// <param name="p_位置の倍率">位置ごとに掛ける倍率 (なければ 1)</param>
        /// <returns>位置ごとの始まりの数</returns>
        private static long[] Get_始まり(IReadOnlyList<(int A_始まり, int A_長さ, double A_倍率)> p_区間群, Func<int, double>? p_位置の倍率 = null)
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_倍率 = Enumerable.Repeat(1D, C_周長).ToArray();
            foreach (var (l_a, l_長さ, l_f) in p_区間群)
            {
                for (var l_位置 = l_a; l_位置 < l_a + l_長さ; l_位置++)
                {
                    l_倍率[l_位置 % C_周長] = l_f;
                }
            }

            var l_結果 = new long[C_周長];
            for (var l_位置 = 0; l_位置 < C_周長; l_位置++)
            {
                l_結果[l_位置] = Get_ポアソン(l_乱数, C_密度 * l_倍率[l_位置] * (p_位置の倍率?.Invoke(l_位置) ?? 1D));
            }

            return l_結果;
        }

        /// <summary>
        /// ポアソン分布の乱数 (Knuth の方法)
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_平均">平均</param>
        /// <returns>乱数</returns>
        private static long Get_ポアソン(Random p_乱数, double p_平均)
        {
            var l_下限 = Math.Exp(-p_平均);
            var l_積 = 1D;
            var l_数 = -1L;
            do
            {
                l_数++;
                l_積 *= p_乱数.NextDouble();
            }
            while (l_積 > l_下限);
            return l_数;
        }

        #endregion
    }
}
