using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 端の積み上がりのない環で、深さが約 2 倍の区間から長い末端反復を見つける
    /// </summary>
    /// <remarks>
    /// 末端反復 (DTR) を持つ線状のゲノムは、1 分子に反復を 2 コピー持つ。de Bruijn グラフでは 2 コピーが 1 つに潰れて環に閉じるので、
    /// 潰れた区間だけ深さが約 2 倍になる。分子の端を残さないライブラリ (Nextera 系) では端の積み上がりが出ないので、この段差だけが手がかりになる。
    /// 分岐のない環で深さが 2 倍の区間ができるのは、ほぼ末端反復のときだけ (環状ゲノムの中の反復なら、反復の前後で分岐が出る)。
    /// 窓ごとの深さを中央値で割り、1.5 を引いた値の和が最大になる連続区間を探して、次をすべて満たすときだけ末端反復と決める。
    /// - 区間が 3 窓以上・C_最短の反復長 以上で、環の C_反復長の上限の割合 以下
    /// - 和が C_和の下限 以上、区間の中の平均が外の中央値の C_比の下限 から C_比の上限 倍、中の窓の C_越える窓の割合 以上が 1.5 倍を超える
    /// - 外の窓のばらつき (変動係数) が C_外のばらつきの上限 以下 (ばらつきの大きいライブラリでは段差を信じない)
    /// - 区間を除いて探し直した 2 番目の区間の和が、最大の C_2番目の割合 以下 (段差が 1 か所に絞れる)
    /// - 両端のすぐ外の 2 窓のどちらかが外の中央値の C_縁の外の上限 倍以下 (なだらかな盛り上がりではなく段差)
    /// 端は塩基単位で詰めるが、分子の端を含む断片が失われるライブラリでは端の近くの深さが下がるので、端は内側へずれる。
    /// 内側へのずれは真のゲノムの両端を少し欠いた部分配列になるだけで、別の場所を繋がない。外へは広げない。
    /// 約 1.5 kb より短い末端反復 (T7 の 160 bp など) は深さでは見分けられない。
    /// </remarks>
    internal static class TerminalRepeatDepthDetector
    {
        #region 定数

        /// <summary>
        /// 窓の幅の下限 (塩基)
        /// </summary>
        public const int C_窓の幅の下限 = 500;

        /// <summary>
        /// 1 窓あたりに見込むリードの始まりの数
        /// </summary>
        public const double C_窓あたりの始まり = 400D;

        /// <summary>
        /// 判定に要る窓の数の下限
        /// </summary>
        public const int C_窓の数の下限 = 10;

        /// <summary>
        /// 区間に要る窓の数の下限
        /// </summary>
        public const int C_区間の窓の数の下限 = 3;

        /// <summary>
        /// 末端反復とみなす長さの下限 (塩基)
        /// </summary>
        public const int C_最短の反復長 = 1_500;

        /// <summary>
        /// 末端反復の長さの上限 (環の周長に対する割合)
        /// </summary>
        public const double C_反復長の上限の割合 = 0.25D;

        /// <summary>
        /// 区間を探すときに差し引く値 (1 倍と 2 倍の中ほど)
        /// </summary>
        public const double C_差し引く値 = 1.5D;

        /// <summary>
        /// 区間の和の下限
        /// </summary>
        public const double C_和の下限 = 1.0D;

        /// <summary>
        /// 区間の中の平均と外の中央値の比の下限
        /// </summary>
        public const double C_比の下限 = 1.5D;

        /// <summary>
        /// 区間の中の平均と外の中央値の比の上限
        /// </summary>
        public const double C_比の上限 = 2.3D;

        /// <summary>
        /// 区間の中で 1.5 倍を超える窓の割合の下限
        /// </summary>
        public const double C_越える窓の割合 = 0.7D;

        /// <summary>
        /// 外の窓の変動係数の上限
        /// </summary>
        public const double C_外のばらつきの上限 = 0.35D;

        /// <summary>
        /// 2 番目の区間の和の、最大に対する割合の上限
        /// </summary>
        public const double C_2番目の割合 = 0.25D;

        /// <summary>
        /// 区間の両端のすぐ外の窓に求める、外の中央値に対する倍率の上限
        /// </summary>
        public const double C_縁の外の上限 = 1.25D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 環の上のリードの始まりから、深さが約 2 倍の区間を末端反復として探す
        /// </summary>
        /// <param name="p_始まり">環の位置ごとの、両鎖のリードの始まりの数</param>
        /// <returns>見つけた区間 (見つからなければ A_始まりが null) と判定の内訳</returns>
        public static 深さの段差 Get_末端反復(long[] p_始まり)
        {
            var l_周長 = p_始まり.Length;
            var l_総数 = p_始まり.Sum();
            if (l_周長 == 0 || l_総数 == 0)
            {
                return new 深さの段差(null, 0, "始まりなし");
            }

            var l_密度 = (double)l_総数 / l_周長;
            var l_幅 = Math.Max(C_窓の幅の下限, (int)Math.Ceiling(C_窓あたりの始まり / l_密度));
            var l_窓数 = l_周長 / l_幅;
            if (l_窓数 < C_窓の数の下限)
            {
                return new 深さの段差(null, 0, FormattableString.Invariant($"窓 {l_窓数} 個 (幅 {l_幅}) で足りない"));
            }

            var l_窓 = new double[l_窓数];
            for (var l_番号 = 0; l_番号 < l_窓数; l_番号++)
            {
                var l_窓の和 = 0L;
                for (var l_位置 = l_番号 * l_幅; l_位置 < (l_番号 + 1) * l_幅; l_位置++)
                {
                    l_窓の和 += p_始まり[l_位置];
                }

                l_窓[l_番号] = l_窓の和;
            }

            var l_中央値 = Get_中央値(l_窓);
            if (l_中央値 <= 0D)
            {
                return new 深さの段差(null, 0, "窓の中央値が 0");
            }

            var l_比 = l_窓.Select(x => x / l_中央値).ToArray();
            var l_最長 = (int)(l_窓数 * C_反復長の上限の割合);
            var (l_和, l_a, l_長さ) = Get_最大の区間(l_比, l_最長, null);
            if (l_長さ == 0)
            {
                return new 深さの段差(null, 0, "区間なし");
            }

            var l_中 = Enumerable.Range(0, l_長さ).Select(x => l_比[(l_a + x) % l_窓数]).ToArray();
            var l_外 = Enumerable.Range(0, l_窓数 - l_長さ).Select(x => l_比[(l_a + l_長さ + x) % l_窓数]).ToArray();
            var l_外の中央値 = Get_中央値(l_外);
            var l_外の平均 = l_外.Average();
            var l_ばらつき = Math.Sqrt(l_外.Select(x => (x - l_外の平均) * (x - l_外の平均)).Average()) / l_外の平均;
            var l_中外比 = l_中.Average() / l_外の中央値;
            var l_越える割合 = (double)l_中.Count(x => x / l_外の中央値 > C_差し引く値) / l_長さ;
            var l_区間 = new HashSet<int>(Enumerable.Range(0, l_長さ).Select(x => (l_a + x) % l_窓数));
            var (l_2番目, _, _) = Get_最大の区間(l_比, l_最長, l_区間);
            var l_縁の外 = Math.Max(
                Math.Min(l_比[(l_a - 1 + l_窓数) % l_窓数], l_比[(l_a - 2 + l_窓数) % l_窓数]),
                Math.Min(l_比[(l_a + l_長さ) % l_窓数], l_比[(l_a + l_長さ + 1) % l_窓数])) / l_外の中央値;
            var l_内訳 = FormattableString.Invariant($"窓 {l_窓数} 個 (幅 {l_幅})、区間 {l_a * l_幅}-{(((l_a + l_長さ - 1) % l_窓数) + 1) * l_幅}、和 {l_和:F2}、中外比 {l_中外比:F2}、1.5 倍を超える窓 {l_越える割合:F2}、外のばらつき {l_ばらつき:F3}、2 番目 {l_2番目:F2}、縁の外 {l_縁の外:F2}");
            var l_Is段差 = l_長さ >= C_区間の窓の数の下限
                && l_長さ * l_幅 >= C_最短の反復長
                && l_和 >= C_和の下限
                && l_中外比 >= C_比の下限 && l_中外比 <= C_比の上限
                && l_越える割合 >= C_越える窓の割合
                && l_ばらつき <= C_外のばらつきの上限
                && l_2番目 <= C_2番目の割合 * l_和
                && l_縁の外 <= C_縁の外の上限;
            if (!l_Is段差)
            {
                return new 深さの段差(null, 0, l_内訳);
            }

            var l_外の密度 = l_外の中央値 * l_中央値 / l_幅;
            var l_窓の終わり = ((((l_a + l_長さ - 1) % l_窓数) + 1) * l_幅) + (l_a + l_長さ > l_窓数 ? l_周長 : 0);
            var (l_始まり, l_反復長) = Get_詰めた端(p_始まり, l_a * l_幅, l_窓の終わり, l_幅, l_外の密度);
            if (l_反復長 < C_最短の反復長 || l_反復長 > l_周長 * C_反復長の上限の割合)
            {
                return new 深さの段差(null, 0, l_内訳 + FormattableString.Invariant($"、詰めた長さ {l_反復長} が範囲外"));
            }

            return new 深さの段差(l_始まり, l_反復長, l_内訳 + FormattableString.Invariant($"、詰めた区間 {l_始まり}-{(l_始まり + l_反復長) % l_周長}"));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 中央値
        /// </summary>
        /// <param name="p_値群">値</param>
        /// <returns>中央値</returns>
        private static double Get_中央値(IReadOnlyCollection<double> p_値群)
        {
            var l_並べた = p_値群.Order().ToArray();
            return l_並べた.Length % 2 == 1 ? l_並べた[l_並べた.Length / 2] : (l_並べた[(l_並べた.Length / 2) - 1] + l_並べた[l_並べた.Length / 2]) / 2D;
        }

        /// <summary>
        /// 環の上で、(比 - 1.5) の和が最大になる連続区間を探す
        /// </summary>
        /// <param name="p_比">窓ごとの、中央値に対する比</param>
        /// <param name="p_最長">区間の窓の数の上限</param>
        /// <param name="p_除く窓">区間に含めない窓 (なければ null)</param>
        /// <returns>和、始まりの窓、窓の数 (見つからなければ窓の数 0)</returns>
        private static (double A_和, int A_始まり, int A_長さ) Get_最大の区間(double[] p_比, int p_最長, HashSet<int>? p_除く窓)
        {
            var l_窓数 = p_比.Length;
            (double A_和, int A_始まり, int A_長さ) l_最大 = (0D, 0, 0);
            for (var l_a = 0; l_a < l_窓数; l_a++)
            {
                var l_和 = 0D;
                for (var l_長さ = 1; l_長さ <= p_最長; l_長さ++)
                {
                    var l_窓 = (l_a + l_長さ - 1) % l_窓数;
                    if (p_除く窓?.Contains(l_窓) == true)
                    {
                        break;
                    }

                    l_和 += p_比[l_窓] - C_差し引く値;
                    if (l_和 > l_最大.A_和)
                    {
                        l_最大 = (l_和, l_a, l_長さ);
                    }
                }
            }

            return l_最大;
        }

        /// <summary>
        /// 区間の両端を、すぐ内外の 1 窓の中で塩基単位に詰める ((始まり - 1.5 × 外の密度) の和が最大になる位置)
        /// </summary>
        /// <param name="p_始まり">位置ごとの始まりの数</param>
        /// <param name="p_区間の始まり">窓で見た区間の始まり</param>
        /// <param name="p_区間の終わり">窓で見た区間の終わり (この位置は含まない、周長を超えてよい)</param>
        /// <param name="p_幅">窓の幅</param>
        /// <param name="p_外の密度">区間の外の 1 塩基あたりの始まりの数</param>
        /// <returns>詰めた区間の始まりと長さ</returns>
        private static (int A_始まり, int A_長さ) Get_詰めた端(long[] p_始まり, int p_区間の始まり, int p_区間の終わり, int p_幅, double p_外の密度)
        {
            var l_周長 = p_始まり.Length;
            var l_差し引く = C_差し引く値 * p_外の密度;
            var l_最良の始まり = p_区間の始まり;
            var l_最大 = double.MinValue;
            var l_和 = 0D;
            for (var l_位置 = p_区間の始まり + p_幅 - 1; l_位置 >= p_区間の始まり - p_幅; l_位置--)
            {
                l_和 += p_始まり[((l_位置 % l_周長) + l_周長) % l_周長] - l_差し引く;
                if (l_和 > l_最大)
                {
                    l_最大 = l_和;
                    l_最良の始まり = l_位置;
                }
            }

            var l_最良の終わり = p_区間の終わり;
            l_最大 = double.MinValue;
            l_和 = 0D;
            for (var l_位置 = p_区間の終わり - p_幅; l_位置 < p_区間の終わり + p_幅; l_位置++)
            {
                l_和 += p_始まり[l_位置 % l_周長] - l_差し引く;
                if (l_和 > l_最大)
                {
                    l_最大 = l_和;
                    l_最良の終わり = l_位置 + 1;
                }
            }

            return ((((l_最良の始まり % l_周長) + l_周長) % l_周長, l_最良の終わり - l_最良の始まり));
        }

        #endregion
    }
}
