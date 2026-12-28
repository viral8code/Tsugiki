using Tsugiki.Commons;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 決まった道のうち、配列に (どちらかの向きで) 含まれるものを、配列を 1 回なめるだけで全部見つける
    /// </summary>
    /// <remarks>
    /// 道と配列の組ごとに文字列を探すと、本数の掛け算で遅くなる (LSDV は 1 万 4 千本で、探すだけで 80 秒かかっていた)。
    /// 道の頭の C_頭の長さ 塩基を 2 ビットずつ詰めた表を引き、当たった所だけ全体を比べる。
    /// </remarks>
    internal sealed class PathLocator
    {
        #region 定数

        /// <summary>
        /// 表に入れる、道の頭の長さ
        /// </summary>
        public const int C_頭の長さ = 31;

        #endregion

        #region フィールド

        /// <summary>
        /// 頭の値 → 道の番号、探す向きの配列、逆の向きか
        /// </summary>
        private readonly Dictionary<ulong, List<(int A_番号, string A_配列, bool A_Is逆)>> _頭 = [];

        /// <summary>
        /// 表に入れられない道 (短い、頭に A/C/G/T 以外を含む)。1 つずつ探す
        /// </summary>
        private readonly List<(int A_番号, string A_配列, bool A_Is逆)> _ほか = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 探す道がないか
        /// </summary>
        public bool A_Is空 => this._頭.Count == 0 && this._ほか.Count == 0;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 探す道を決める
        /// </summary>
        /// <param name="p_道群">道</param>
        public PathLocator(IEnumerable<string> p_道群)
        {
            foreach (var (l_道, l_番号) in p_道群.Select(static (x, i) => (x, i)))
            {
                foreach (var (l_配列, l_Is逆) in new[] { (l_道, false), (Util.V_逆相補(l_道), true), })
                {
                    if (l_配列.Length < C_頭の長さ || ReadStartCounter.Get_詰めた値(l_配列, 0, C_頭の長さ) is not { } l_値)
                    {
                        this._ほか.Add((l_番号, l_配列, l_Is逆));
                        continue;
                    }

                    if (!this._頭.TryGetValue(l_値, out var l_一覧))
                    {
                        l_一覧 = [];
                        this._頭[l_値] = l_一覧;
                    }

                    l_一覧.Add((l_番号, l_配列, l_Is逆));
                }
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列に含まれる道と、その最初の位置
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>道の番号 → 道の向きで最初に出る位置。その向きで出なければ、逆の向きで最初に出る位置</returns>
        public Dictionary<int, int> Get_位置群(string p_配列)
        {
            Dictionary<int, int> l_順 = [];
            Dictionary<int, int> l_逆 = [];
            foreach (var (l_番号, l_道, l_Is逆) in this._ほか)
            {
                var l_位置 = p_配列.IndexOf(l_道, StringComparison.Ordinal);
                if (l_位置 >= 0)
                {
                    _ = (l_Is逆 ? l_逆 : l_順).TryAdd(l_番号, l_位置);
                }
            }

            const ulong c_覆い = (1UL << (2 * C_頭の長さ)) - 1;
            var l_値 = 0UL;
            var l_続いた数 = 0;
            for (var l_末尾 = 0; this._頭.Count > 0 && l_末尾 < p_配列.Length; l_末尾++)
            {
                var l_ID = Util.Get_塩基ID(p_配列[l_末尾]);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_続いた数 = 0;
                    continue;
                }

                l_値 = ((l_値 << 2) | (uint)(l_ID - 1)) & c_覆い;
                if (++l_続いた数 < C_頭の長さ || !this._頭.TryGetValue(l_値, out var l_一覧))
                {
                    continue;
                }

                var l_始まり = l_末尾 - C_頭の長さ + 1;
                foreach (var (l_番号, l_道, l_Is逆) in l_一覧)
                {
                    var l_見つけた群 = l_Is逆 ? l_逆 : l_順;
                    if (!l_見つけた群.ContainsKey(l_番号) && l_始まり + l_道.Length <= p_配列.Length && string.CompareOrdinal(p_配列, l_始まり, l_道, 0, l_道.Length) == 0)
                    {
                        l_見つけた群[l_番号] = l_始まり;
                    }
                }
            }

            foreach (var (l_番号, l_位置) in l_逆)
            {
                _ = l_順.TryAdd(l_番号, l_位置);
            }

            return l_順;
        }

        #endregion
    }
}
