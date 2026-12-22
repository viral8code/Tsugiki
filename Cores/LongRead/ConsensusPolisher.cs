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

        /// <summary>
        /// 鎖で割れた列を直すのに要る、鎖ごとのリードの数
        /// </summary>
        private const int C_鎖ごとのリードの下限 = 10;

        /// <summary>
        /// 鎖で割れた列で G か C を選ぶのに要る、その鎖の中の割合
        /// </summary>
        private const double C_選ぶ鎖の割合の下限 = 0.4D;

        /// <summary>
        /// 鎖で割れた列で G か C を選ぶのに要る、反対の鎖の中の割合
        /// </summary>
        private const double C_反対の鎖の割合の下限 = 0.1D;

        /// <summary>
        /// 欠けた塩基の候補にする挿入の長さの上限
        /// </summary>
        private const int C_挿入の長さの上限 = 6;

        /// <summary>
        /// 欠けた塩基の候補にするのに要る、同じ挿入を持つリードの数
        /// </summary>
        private const int C_挿入のリードの下限 = 3;

        /// <summary>
        /// 欠けた塩基の候補にするのに要る、列の深さに対する同じ挿入を持つリードの割合
        /// </summary>
        private const double C_挿入の割合の下限 = 0.08D;

        /// <summary>
        /// 欠けた塩基を確かめる窓の、反復の外に含める塩基の数
        /// </summary>
        private const int C_窓の脇 = 3;

        /// <summary>
        /// 欠けた塩基を確かめる窓の長さの上限
        /// </summary>
        private const int C_窓の上限 = 100;

        /// <summary>
        /// 塩基を足すのに要る、両鎖それぞれの、足した窓と一致するリードの割合 (足す前と足した後のどちらかに一致するリードの中で)
        /// </summary>
        private const double C_足す両鎖の割合の下限 = 0.1D;

        /// <summary>
        /// 塩基を足すのに要る、両鎖を合わせた割合
        /// </summary>
        private const double C_足す全体の割合の下限 = 0.5D;

        /// <summary>
        /// 列に並ぶ値の種類 (4 塩基と欠失)
        /// </summary>
        private const int C_列の種類 = 5;

        /// <summary>
        /// 欠失を表す値
        /// </summary>
        private const int C_欠失の値 = 4;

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

        /// <summary>
        /// 両鎖の最も多い塩基が A と G、または T と C に割れた列を、G か C にした配列を返す (長さは変わらない)
        /// </summary>
        /// <remarks>
        /// 修飾された塩基のある配列 (大腸菌などの dam の GATC、dcm の CCWGG) では、Nanopore は片方の鎖で決まって G を A、C を T と読む。
        /// 本物の違いは両鎖に出るので、鎖で割れた列は読み誤りで、G か C を読んでいる鎖の方が正しい。
        /// 鎖の割れた区間を割合で選ぶだけでは、読み誤る鎖の方が揃っていると誤った方を取るため、列ごとに直す。
        /// 片方の鎖が A や T しか読んでいない列は別の読み誤りのことがあるので、G か C が反対の鎖にも出る列だけを直す。
        /// </remarks>
        /// <param name="p_配列">磨いた配列</param>
        /// <param name="p_並び群">当たりの向きに揃えたリードと、その並びと向き (p_配列 に並べ直したもの)</param>
        /// <returns>直した配列と、直した塩基の数</returns>
        public static (byte[] A_配列, int A_直した数) Get_鎖で割れた塩基を直した配列(byte[] p_配列, IReadOnlyList<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> p_並び群)
        {
            // 列ごと・鎖ごとの、塩基 (0 から 3) と欠失の数
            var l_数 = new int[p_配列.Length * 2 * C_列の種類];
            foreach (var (l_リード, l_並び, l_Is逆) in p_並び群)
            {
                var l_鎖 = l_Is逆 ? C_列の種類 : 0;
                for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
                {
                    var l_始まり = l_並び.A_位置群[l_列];
                    var l_値 = l_並び.A_位置群[l_列 + 1] == l_始まり ? C_欠失の値 : l_リード[l_始まり];
                    l_数[((l_並び.A_対象開始 + l_列) * 2 * C_列の種類) + l_鎖 + l_値]++;
                }
            }

            var l_結果 = (byte[])p_配列.Clone();
            var l_直した数 = 0;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_順 = Get_列の最多(l_数.AsSpan(l_位置 * 2 * C_列の種類, C_列の種類));
                var l_逆 = Get_列の最多(l_数.AsSpan((l_位置 * 2 * C_列の種類) + C_列の種類, C_列の種類));
                if (l_順.A_値 == C_欠失の値 || l_逆.A_値 == C_欠失の値 || !Is塩基の置き換わり(l_順.A_値, l_逆.A_値))
                {
                    continue;
                }

                // C と G の符号は 1 と 2。修飾による読み誤りは一部のリードに留まるので、G か C は反対の鎖にも少しは出る
                var l_Is順を選ぶ = l_順.A_値 is 1 or 2;
                var l_選ぶ = l_Is順を選ぶ ? l_順 : l_逆;
                var l_反対 = l_数.AsSpan((l_位置 * 2 * C_列の種類) + (l_Is順を選ぶ ? C_列の種類 : 0), C_列の種類);
                if (l_選ぶ.A_割合 >= C_選ぶ鎖の割合の下限
                    && l_反対[l_選ぶ.A_値] >= C_反対の鎖の割合の下限 * (l_反対[0] + l_反対[1] + l_反対[2] + l_反対[3] + l_反対[4])
                    && l_結果[l_位置] != l_選ぶ.A_値)
                {
                    l_結果[l_位置] = (byte)l_選ぶ.A_値;
                    l_直した数++;
                }
            }

            return (l_結果, l_直した数);
        }

        /// <summary>
        /// 欠けた塩基を足す位置と塩基を返す (配列は変えない)
        /// </summary>
        /// <remarks>
        /// Nanopore は同じ塩基の連続や短い反復の単位を読み落としやすく、区間の多数決でも、反復の中の区切りの左右に票が割れると単位が欠ける。
        /// 一部のリードにある短い挿入を候補にし、反復をまたぐ窓の部分列が、足す前と足した後のどちらに一致するかを鎖ごとに数える。
        /// 両鎖を合わせて半分以上が足した後を読み、どちらの鎖にも 1 割以上出るものを足す。
        /// 片方の鎖だけに出るものは読み誤りのことがあるので足さない。塩基を減らすことはしない。
        /// </remarks>
        /// <param name="p_配列">磨いた配列</param>
        /// <param name="p_並び群">当たりの向きに揃えたリードと、その並びと向き (p_配列 に並べ直したもの)</param>
        /// <param name="p_から">調べる位置の始まり</param>
        /// <param name="p_まで">調べる位置の終わり (含まない)</param>
        /// <returns>位置の順の、直後に足す位置と塩基</returns>
        public static List<(int A_位置, byte[] A_塩基)> Get_欠けた塩基(byte[] p_配列, IReadOnlyList<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> p_並び群, int p_から, int p_まで)
        {
            var l_深さ = new int[p_配列.Length];
            var l_挿入 = new Dictionary<string, int>?[p_配列.Length];
            foreach (var (l_リード, l_並び, _) in p_並び群)
            {
                for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
                {
                    var l_位置 = l_並び.A_対象開始 + l_列;
                    var l_始まり = l_並び.A_位置群[l_列];
                    var l_長さ = l_並び.A_位置群[l_列 + 1] - l_始まり - 1;
                    l_深さ[l_位置]++;
                    if (l_長さ >= 1 && l_長さ <= C_挿入の長さの上限)
                    {
                        var l_部分 = LongSequence.Get_文字列(l_リード.AsSpan(l_始まり + 1, l_長さ));
                        var l_数 = l_挿入[l_位置] ??= new(StringComparer.Ordinal);
                        l_数[l_部分] = l_数.GetValueOrDefault(l_部分) + 1;
                    }
                }
            }

            var l_順 = p_並び群.OrderBy(static x => x.A_並び.A_対象開始).ToList();
            List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_有効 = [];
            var l_次 = 0;
            var l_配列 = LongSequence.Get_文字列(p_配列);
            HashSet<(int, int, string)> l_調べた = [];
            List<(int A_位置, byte[] A_塩基, int A_から, int A_まで, double A_割合)> l_候補 = [];
            for (var l_位置 = p_から; l_位置 < p_まで; l_位置++)
            {
                if (l_挿入[l_位置] is not { } l_数)
                {
                    continue;
                }

                foreach (var (l_足す, l_本数) in l_数.OrderByDescending(static x => x.Value).ThenBy(static x => x.Key, StringComparer.Ordinal))
                {
                    if (l_本数 < C_挿入のリードの下限 || l_本数 < C_挿入の割合の下限 * l_深さ[l_位置])
                    {
                        continue;
                    }

                    var (l_a, l_b) = Get_窓(l_配列, l_位置, l_足す);
                    if (l_a < 0 || l_b > l_配列.Length || l_b - l_a > C_窓の上限)
                    {
                        continue;
                    }

                    var l_前 = l_配列[l_a..l_b];
                    var l_後 = string.Concat(l_配列.AsSpan(l_a, l_位置 + 1 - l_a), l_足す, l_配列.AsSpan(l_位置 + 1, l_b - l_位置 - 1));
                    if (!l_調べた.Add((l_a, l_b, l_後)))
                    {
                        continue;
                    }

                    while (l_次 < l_順.Count && l_順[l_次].A_並び.A_対象開始 <= l_a)
                    {
                        l_有効.Add(l_順[l_次++]);
                    }

                    // 窓の始まりは位置の順に並ばないので、ここでは今の位置より手前で終わったリードだけを除く
                    _ = l_有効.RemoveAll(x => x.A_並び.A_対象終了 <= l_位置 - C_窓の上限);
                    Span<int> l_通し = [0, 0];
                    Span<int> l_前の数 = [0, 0];
                    Span<int> l_後の数 = [0, 0];
                    foreach (var (l_リード, l_並び, l_Is逆) in l_有効)
                    {
                        if (l_並び.A_対象開始 > l_a || l_並び.A_対象終了 < l_b)
                        {
                            continue;
                        }

                        var l_始まり = l_並び.A_位置群[l_a - l_並び.A_対象開始];
                        var l_終わり = l_並び.A_位置群[l_b - l_並び.A_対象開始];
                        var l_部分 = LongSequence.Get_文字列(l_リード.AsSpan(l_始まり, l_終わり - l_始まり));
                        var l_鎖 = l_Is逆 ? 1 : 0;
                        l_通し[l_鎖]++;
                        if (string.Equals(l_部分, l_前, StringComparison.Ordinal))
                        {
                            l_前の数[l_鎖]++;
                        }
                        else if (string.Equals(l_部分, l_後, StringComparison.Ordinal))
                        {
                            l_後の数[l_鎖]++;
                        }
                    }

                    if (l_通し[0] < C_鎖ごとのリードの下限 || l_通し[1] < C_鎖ごとのリードの下限
                        || l_前の数[0] + l_後の数[0] == 0 || l_前の数[1] + l_後の数[1] == 0)
                    {
                        continue;
                    }

                    var l_順の割合 = (double)l_後の数[0] / (l_前の数[0] + l_後の数[0]);
                    var l_逆の割合 = (double)l_後の数[1] / (l_前の数[1] + l_後の数[1]);
                    var l_全体の割合 = (double)(l_後の数[0] + l_後の数[1]) / (l_前の数[0] + l_後の数[0] + l_前の数[1] + l_後の数[1]);
                    if (Math.Min(l_順の割合, l_逆の割合) >= C_足す両鎖の割合の下限 && l_全体の割合 >= C_足す全体の割合の下限)
                    {
                        l_候補.Add((l_位置, LongSequence.Get_符号列(l_足す), l_a, l_b, l_全体の割合));
                    }
                }
            }

            // 窓の重なる候補は同じ所の別の直し方のことがあるので、足した後を読むリードの割合の高い方だけを取る
            List<(int A_位置, byte[] A_塩基, int A_から, int A_まで, double A_割合)> l_取る = [];
            foreach (var l_一つ in l_候補.OrderByDescending(static x => x.A_割合).ThenBy(static x => x.A_位置))
            {
                if (l_取る.All(x => l_一つ.A_まで <= x.A_から || x.A_まで <= l_一つ.A_から))
                {
                    l_取る.Add(l_一つ);
                }
            }

            return [.. l_取る.OrderBy(static x => x.A_位置).Select(static x => (x.A_位置, x.A_塩基))];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 挿入を確かめる窓 (挿入を足すと反復になる範囲と、その両側の数塩基)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">この直後に足す</param>
        /// <param name="p_足す">足す塩基</param>
        /// <returns>足す前の配列の上の区間 [a, b)</returns>
        private static (int A_a, int A_b) Get_窓(string p_配列, int p_位置, string p_足す)
        {
            var l_単位 = p_足す.Length;
            var l_始点 = Math.Max(0, p_位置 + 1 - C_窓の上限);
            var l_後 = string.Concat(p_配列.AsSpan(l_始点, p_位置 + 1 - l_始点), p_足す, p_配列.AsSpan(p_位置 + 1, Math.Min(C_窓の上限, p_配列.Length - p_位置 - 1)));
            var l_左 = p_位置 + 1 - l_始点;
            while (l_左 > 0 && l_後[l_左 - 1] == l_後[l_左 - 1 + l_単位])
            {
                l_左--;
            }

            var l_右 = p_位置 + 1 - l_始点 + l_単位;
            while (l_右 < l_後.Length && l_後[l_右] == l_後[l_右 - l_単位])
            {
                l_右++;
            }

            return (l_始点 + l_左 - C_窓の脇, l_始点 + l_右 - l_単位 + C_窓の脇);
        }

        /// <summary>
        /// 2 つの塩基が A と G、または C と T の組か (符号は A=0、C=1、G=2、T=3)
        /// </summary>
        /// <param name="p_a">塩基</param>
        /// <param name="p_b">塩基</param>
        /// <returns>組なら真</returns>
        private static bool Is塩基の置き換わり(int p_a, int p_b)
        {
            return (p_a ^ p_b) == 2;
        }

        /// <summary>
        /// 列の中の、1 つの鎖の最も多い値とその割合
        /// </summary>
        /// <param name="p_数">塩基と欠失の数</param>
        /// <returns>値と割合 (リードが下限に満たなければ欠失、割合 0)</returns>
        private static (int A_値, double A_割合) Get_列の最多(ReadOnlySpan<int> p_数)
        {
            var l_値 = 0;
            var l_合計 = 0;
            for (var l_番 = 0; l_番 < p_数.Length; l_番++)
            {
                l_合計 += p_数[l_番];
                if (p_数[l_番] > p_数[l_値])
                {
                    l_値 = l_番;
                }
            }

            return l_合計 < C_鎖ごとのリードの下限 ? (C_欠失の値, 0D) : (l_値, (double)p_数[l_値] / l_合計);
        }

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
