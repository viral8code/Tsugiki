namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 並べたリードの多数決で配列を磨く
    /// </summary>
    /// <remarks>
    /// ほとんどのリードが一致する列を区切りにして配列を小区間に分け、合わない列のある区間は、区間を通して読んだリードの部分列のうち、
    /// ほかの部分列との編集距離の合計が最小のもの (中央の列) に置き換える。塩基 1 つずつの多数決と違い、
    /// 同じ塩基の連続の長さや近くに固まった誤りも、まとまった列として選べる。
    /// Nanopore の誤りには片方の鎖にだけ決まって出るもの (長い同じ塩基の連続が短く読まれるなど) があるので、
    /// 両鎖の最も多い部分列が割れた区間は、ばらつきの小さい (最も多い部分列の割合が高い) 鎖の方を取る。
    /// </remarks>
    internal static class ConsensusPolisher
    {
        #region 定数

        /// <summary>
        /// 列が揃っているとみなす、一致するリードの割合
        /// </summary>
        private const double C_揃った割合 = 0.8D;

        /// <summary>
        /// 置き換えを決めるのに要るリードの数
        /// </summary>
        private const int C_リードの下限 = 3;

        /// <summary>
        /// 区切りのない区間の長さの上限
        /// </summary>
        private const int C_区間の上限 = 40;

        /// <summary>
        /// 中央の列の候補にする部分列の数
        /// </summary>
        private const int C_候補の数 = 16;

        /// <summary>
        /// 距離の合計に入れる部分列の種類の数
        /// </summary>
        private const int C_比べる種類の数 = 100;

        /// <summary>
        /// 片方の鎖の最も多い部分列を取るのに要る、その鎖の中の割合
        /// </summary>
        private const double C_鎖の中の割合の下限 = 0.5D;

        /// <summary>
        /// 長さを数え直す、同じ塩基の連続の長さの下限
        /// </summary>
        private const int C_連続の下限 = 4;

        /// <summary>
        /// 連続の長さを読むとき、両側に含める列の数
        /// </summary>
        private const int C_連続の脇 = 2;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 1 回磨いた配列を返す
        /// </summary>
        /// <param name="p_配列">磨く前の配列</param>
        /// <param name="p_並び群">当たりの向きに揃えたリードと、その並び</param>
        /// <returns>磨いた配列と、置き換えた区間の数</returns>
        public static (byte[] A_配列, int A_置き換えた数) Get_磨いた配列(byte[] p_配列, IReadOnlyList<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> p_並び群)
        {
            var l_長さ = p_配列.Length;
            var l_深さ = new int[l_長さ];
            var l_一致 = new int[l_長さ];
            foreach (var (l_リード, l_並び, _) in p_並び群)
            {
                for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
                {
                    var l_位置 = l_並び.A_対象開始 + l_列;
                    var l_始まり = l_並び.A_位置群[l_列];
                    l_深さ[l_位置]++;
                    if (l_並び.A_位置群[l_列 + 1] - l_始まり == 1 && l_リード[l_始まり] == p_配列[l_位置])
                    {
                        l_一致[l_位置]++;
                    }
                }
            }

            var l_揃い = new bool[l_長さ];
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                l_揃い[l_位置] = l_深さ[l_位置] < C_リードの下限 || l_一致[l_位置] >= C_揃った割合 * l_深さ[l_位置];
            }

            var l_区切り = Get_区切り(p_配列, l_揃い);
            var l_順 = p_並び群.OrderBy(static x => x.A_並び.A_対象開始).ToList();
            List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_有効 = [];
            var l_次 = 0;
            List<byte> l_結果 = new(l_長さ + 1024);
            var l_置き換えた数 = 0;
            Dictionary<string, int> l_数 = new(StringComparer.Ordinal);
            Dictionary<string, int>[] l_鎖ごとの数 = [new(StringComparer.Ordinal), new(StringComparer.Ordinal)];
            for (var l_区間 = 0; l_区間 + 1 < l_区切り.Count; l_区間++)
            {
                var l_a = l_区切り[l_区間];
                var l_b = l_区切り[l_区間 + 1];
                while (l_次 < l_順.Count && l_順[l_次].A_並び.A_対象開始 <= l_a)
                {
                    l_有効.Add(l_順[l_次++]);
                }

                _ = l_有効.RemoveAll(x => x.A_並び.A_対象終了 <= l_a);
                if (l_揃い.AsSpan(l_a, l_b - l_a).IndexOf(false) < 0)
                {
                    l_結果.AddRange(p_配列.AsSpan(l_a, l_b - l_a));
                    continue;
                }

                l_数.Clear();
                l_鎖ごとの数[0].Clear();
                l_鎖ごとの数[1].Clear();
                var l_合計 = 0;
                foreach (var (l_リード, l_並び, l_Is逆) in l_有効)
                {
                    if (l_並び.A_対象終了 < l_b)
                    {
                        continue;
                    }

                    var l_始まり = l_並び.A_位置群[l_a - l_並び.A_対象開始];
                    var l_終わり = l_並び.A_位置群[l_b - l_並び.A_対象開始];
                    var l_部分 = LongSequence.Get_文字列(l_リード.AsSpan(l_始まり, l_終わり - l_始まり));
                    l_数[l_部分] = l_数.GetValueOrDefault(l_部分) + 1;
                    var l_鎖 = l_鎖ごとの数[l_Is逆 ? 1 : 0];
                    l_鎖[l_部分] = l_鎖.GetValueOrDefault(l_部分) + 1;
                    l_合計++;
                }

                var l_元 = LongSequence.Get_文字列(p_配列.AsSpan(l_a, l_b - l_a));
                var l_選んだ = l_合計 < C_リードの下限 ? l_元 : Get_鎖の割れた列(l_鎖ごとの数[0], l_鎖ごとの数[1]) ?? Get_中央の列(l_数, l_合計, l_元);
                if (!string.Equals(l_選んだ, l_元, StringComparison.Ordinal))
                {
                    l_置き換えた数++;
                }

                l_結果.AddRange(LongSequence.Get_符号列(l_選んだ));
            }

            return ([.. l_結果], l_置き換えた数);
        }

        /// <summary>
        /// 同じ塩基の長い連続の長さを、鎖ごとに数え直して直した配列を返す
        /// </summary>
        /// <remarks>
        /// Nanopore は長い連続を片方の鎖で短く読む癖があり、区間の部分列の多数決では周りの誤りに票が割れて直らないことがある。
        /// 連続の長さだけを鎖ごとに数え、最も多い長さの割合が高い鎖の方を取る。
        /// </remarks>
        /// <param name="p_配列">磨いた配列</param>
        /// <param name="p_並び群">当たりの向きに揃えたリードと、その並びと向き (p_配列 に並べ直したもの)</param>
        /// <returns>直した配列と、直した連続の数</returns>
        public static (byte[] A_配列, int A_直した数) Get_連続を直した配列(byte[] p_配列, IReadOnlyList<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> p_並び群)
        {
            var l_順 = p_並び群.OrderBy(static x => x.A_並び.A_対象開始).ToList();
            List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_有効 = [];
            var l_次 = 0;
            List<byte> l_結果 = new(p_配列.Length + 1024);
            Dictionary<string, int>[] l_鎖ごとの数 = [new(StringComparer.Ordinal), new(StringComparer.Ordinal)];
            var l_直した数 = 0;
            var l_位置 = 0;
            while (l_位置 < p_配列.Length)
            {
                var l_終わり = l_位置 + 1;
                while (l_終わり < p_配列.Length && p_配列[l_終わり] == p_配列[l_位置])
                {
                    l_終わり++;
                }

                var l_長さ = l_終わり - l_位置;
                var l_a = l_位置 - C_連続の脇;
                var l_b = l_終わり + C_連続の脇;
                var l_新しい長さ = l_長さ;
                if (l_長さ >= C_連続の下限 && l_a >= 0 && l_b <= p_配列.Length)
                {
                    while (l_次 < l_順.Count && l_順[l_次].A_並び.A_対象開始 <= l_a)
                    {
                        l_有効.Add(l_順[l_次++]);
                    }

                    _ = l_有効.RemoveAll(x => x.A_並び.A_対象終了 <= l_a);
                    l_鎖ごとの数[0].Clear();
                    l_鎖ごとの数[1].Clear();
                    foreach (var (l_リード, l_並び, l_Is逆) in l_有効)
                    {
                        if (l_並び.A_対象終了 < l_b)
                        {
                            continue;
                        }

                        var l_始まり = l_並び.A_位置群[l_a - l_並び.A_対象開始];
                        var l_まで = l_並び.A_位置群[l_b - l_並び.A_対象開始];
                        var l_最長 = 0;
                        var l_続き = 0;
                        for (var l_番 = l_始まり; l_番 < l_まで; l_番++)
                        {
                            l_続き = l_リード[l_番] == p_配列[l_位置] ? l_続き + 1 : 0;
                            l_最長 = Math.Max(l_最長, l_続き);
                        }

                        var l_鍵 = l_最長.ToString(System.Globalization.CultureInfo.InvariantCulture);
                        var l_数 = l_鎖ごとの数[l_Is逆 ? 1 : 0];
                        l_数[l_鍵] = l_数.GetValueOrDefault(l_鍵) + 1;
                    }

                    var (l_順の値, l_順の割合) = Get_最多(l_鎖ごとの数[0]);
                    var (l_逆の値, l_逆の割合) = Get_最多(l_鎖ごとの数[1]);
                    if (l_順の値 is not null && l_逆の値 is not null && Math.Max(l_順の割合, l_逆の割合) >= C_鎖の中の割合の下限)
                    {
                        var l_値 = int.Parse(l_順の割合 >= l_逆の割合 ? l_順の値 : l_逆の値, System.Globalization.CultureInfo.InvariantCulture);
                        if (Math.Abs(l_値 - l_長さ) == 1)
                        {
                            l_新しい長さ = l_値;
                            l_直した数++;
                        }
                    }
                }

                for (var l_番 = 0; l_番 < l_新しい長さ; l_番++)
                {
                    l_結果.Add(p_配列[l_位置]);
                }

                l_位置 = l_終わり;
            }

            return ([.. l_結果], l_直した数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 小区間の区切りの位置 (揃った列が 2 つ続き、その 2 塩基が違う所。同じ塩基の連続の中では切らない)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_揃い">列が揃っているか</param>
        /// <returns>0 と長さを含む区切り</returns>
        private static List<int> Get_区切り(byte[] p_配列, bool[] p_揃い)
        {
            List<int> l_区切り = [0];
            for (var l_位置 = 1; l_位置 < p_配列.Length; l_位置++)
            {
                if ((p_揃い[l_位置 - 1] && p_揃い[l_位置] && p_配列[l_位置 - 1] != p_配列[l_位置]) || l_位置 - l_区切り[^1] >= C_区間の上限)
                {
                    l_区切り.Add(l_位置);
                }
            }

            l_区切り.Add(p_配列.Length);
            return l_区切り;
        }

        /// <summary>
        /// 両鎖の最も多い部分列が違うとき、割合の高い鎖の部分列を返す
        /// </summary>
        /// <param name="p_順">順鎖の部分列ごとのリードの数</param>
        /// <param name="p_逆">逆鎖の部分列ごとのリードの数</param>
        /// <returns>選んだ部分列、両鎖が割れていないか、どちらの鎖もはっきりしなければ null</returns>
        private static string? Get_鎖の割れた列(Dictionary<string, int> p_順, Dictionary<string, int> p_逆)
        {
            var (l_順の列, l_順の割合) = Get_最多(p_順);
            var (l_逆の列, l_逆の割合) = Get_最多(p_逆);
            if (l_順の列 is null || l_逆の列 is null || string.Equals(l_順の列, l_逆の列, StringComparison.Ordinal) || Math.Max(l_順の割合, l_逆の割合) < C_鎖の中の割合の下限)
            {
                return null;
            }

            return l_順の割合 >= l_逆の割合 ? l_順の列 : l_逆の列;
        }

        /// <summary>
        /// 最も多い部分列と、その割合
        /// </summary>
        /// <param name="p_数">部分列ごとのリードの数</param>
        /// <returns>部分列 (リードが下限に満たなければ null) と割合</returns>
        private static (string? A_列, double A_割合) Get_最多(Dictionary<string, int> p_数)
        {
            string? l_列 = null;
            var l_最多 = 0;
            var l_合計 = 0;
            foreach (var (l_部分, l_本数) in p_数)
            {
                l_合計 += l_本数;
                if (l_本数 > l_最多 || (l_本数 == l_最多 && string.CompareOrdinal(l_部分, l_列) < 0))
                {
                    l_列 = l_部分;
                    l_最多 = l_本数;
                }
            }

            return l_合計 < C_リードの下限 ? (null, 0D) : (l_列, (double)l_最多 / l_合計);
        }

        /// <summary>
        /// ほかの部分列との編集距離の合計が最小の部分列を選ぶ
        /// </summary>
        /// <param name="p_数">部分列ごとのリードの数</param>
        /// <param name="p_合計">リードの数</param>
        /// <param name="p_元">今の配列の部分列</param>
        /// <returns>選んだ部分列</returns>
        private static string Get_中央の列(Dictionary<string, int> p_数, int p_合計, string p_元)
        {
            var l_順 = p_数.OrderByDescending(static x => x.Value).ThenBy(static x => x.Key, StringComparer.Ordinal).ToList();
            if (l_順[0].Value * 2 > p_合計)
            {
                return l_順[0].Key;
            }

            var l_比べる = l_順.Take(C_比べる種類の数).ToList();
            var l_最良 = p_元;
            var l_最良の距離 = long.MaxValue;
            foreach (var l_候補 in l_順.Take(C_候補の数).Select(static x => x.Key).Append(p_元))
            {
                var l_距離 = 0L;
                foreach (var (l_部分, l_本数) in l_比べる)
                {
                    l_距離 += (long)l_本数 * ReadAligner.Get_編集距離(l_候補, l_部分);
                    if (l_距離 >= l_最良の距離)
                    {
                        break;
                    }
                }

                if (l_距離 < l_最良の距離)
                {
                    l_最良 = l_候補;
                    l_最良の距離 = l_距離;
                }
            }

            return l_最良;
        }

        #endregion
    }
}
