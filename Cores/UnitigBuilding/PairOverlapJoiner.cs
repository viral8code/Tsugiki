using Tsugiki.Commons;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// リード対で相手が 1 つに決まる端を、端どうしの配列の重なりで繋ぐ
    /// </summary>
    /// <remarks>
    /// 端どうしが重なっていても、またぐリードが k-mer の回数の下限に届かないか、重なりの中に 1 塩基の食い違いがあると、k-mer の道はできない
    /// (タイル状のアンプリコンで、隣のアンプリコンと違う塩基が多いときなど)。相手はリード対で決まっているので、重なりは長さを決めるためだけに使う。
    /// 縦の繰り返しの途中で切れた端も、単位の分だけ重なって見える。そこで、重なりの長さが 1 通りに決まらない所と、重なりの先まで読むリードが相手の配列と合わない所は繋がない。
    /// </remarks>
    internal static class PairOverlapJoiner
    {
        #region 定数

        /// <summary>
        /// 違いのない重なりの長さの下限 (塩基)
        /// </summary>
        public const int C_重なりの下限 = 12;

        /// <summary>
        /// 違いのある重なりの長さの下限 (塩基)
        /// </summary>
        public const int C_違いのある重なりの下限 = 50;

        /// <summary>
        /// 重なりの長さの上限 (塩基)
        /// </summary>
        public const int C_重なりの上限 = 300;

        /// <summary>
        /// 重なりの中の違いの数の上限
        /// </summary>
        public const int C_違いの上限 = 2;

        /// <summary>
        /// 違いのある重なりの両端に要る、違いのない長さ (塩基)
        /// </summary>
        public const int C_違いの外側の長さ = 20;

        /// <summary>
        /// リードが重なりの先を読んだとみる長さ (塩基)
        /// </summary>
        public const int C_先を読む長さ = 8;

        /// <summary>
        /// 重なりの先を読むリードのうち、相手の配列と合うものの割合の下限
        /// </summary>
        public const double C_合うリードの割合 = 0.9D;

        /// <summary>
        /// 重なりの先で、相手の配列と違ってよい塩基の割合の上限
        /// </summary>
        public const double C_違ってよい割合 = 0.1D;

        /// <summary>
        /// リードを探す目印の長さ (塩基)
        /// </summary>
        private const int C_目印の長さ = PairLinkJoiner.C_目印の長さ;

        #endregion

        #region 型

        /// <summary>
        /// 重なりの決まった端の組
        /// </summary>
        /// <param name="A_繋ぎ">端の組</param>
        /// <param name="A_前">端 1 が末尾になる向きの配列</param>
        /// <param name="A_後">端 2 が頭になる向きの配列</param>
        /// <param name="A_違い群">重なりの頭から数えた、食い違う位置</param>
        private sealed record 重なる組(PairLinkJoiner.候補 A_繋ぎ, string A_前, string A_後, List<int> A_違い群)
        {
            /// <summary>
            /// 重なりの先を読むリードの数
            /// </summary>
            public int A_先を読む数;

            /// <summary>
            /// そのうち、相手の配列と合う数
            /// </summary>
            public int A_合う数;

            /// <summary>
            /// 食い違う位置ごとの、前の配列の塩基を読むリードの数
            /// </summary>
            public int[] A_前の数 { get; } = new int[A_違い群.Count];

            /// <summary>
            /// 食い違う位置ごとの、後の配列の塩基を読むリードの数
            /// </summary>
            public int[] A_後の数 { get; } = new int[A_違い群.Count];

            /// <summary>
            /// 重なりの長さ
            /// </summary>
            public int A_重なり => this.A_繋ぎ.A_重なり;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リード対で相手が決まり、端どうしが 1 通りに重なる配列を繋ぐ
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_頭の対群">リード対の、それぞれの頭の目印を詰めた値を集める手段 (繋げる端がなければ呼ばない)</param>
        /// <param name="p_リード列">リードの塩基列を、頭から読み直す手段</param>
        /// <param name="p_深さを測る">配列ごとの、k-mer の深さの中央値を測る手段</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (両側の k 塩基ずつを含む)</param>
        /// <param name="p_繋いでよい群">繋いでよい配列 (null ならどれも。ほかの配列は、対の相手を数えるためだけに使う)</param>
        /// <returns>繋いだ後の配列群 (序数順)。繋ぐ所がなければ元のまま</returns>
        public static List<string> Get_繋いだ配列群(List<string> p_配列群, int p_k長, Func<List<(ulong A_順, ulong A_逆)>> p_頭の対群, Func<IEnumerable<string>> p_リード列, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, int p_スレッド数, out List<string> p_繋いだ所, IReadOnlySet<string>? p_繋いでよい群 = null)
        {
            p_繋いだ所 = [];
            var l_長い群 = p_配列群.Where(x => x.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長 && !CircularGenomeResolver.Is環に閉じる(x, p_k長)).ToList();
            if (l_長い群.Count < 2)
            {
                return p_配列群;
            }

            var l_端群 = l_長い群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }).ToList();
            var l_始まり = TipClipper.Get_始まりの表(p_配列群, p_k長);
            var l_動く端 = Enumerable.Range(0, l_端群.Count).Where(Is繋いでよい).ToHashSet();
            if (l_動く端.Select(static x => x >> 1).Distinct().Count() < 2)
            {
                return p_配列群;
            }

            var (l_候補群, l_下, l_上) = PairLinkJoiner.Get_候補群(l_長い群, PairLinkJoiner.Get_目印(l_長い群, p_配列群), p_頭の対群());
            List<重なる組> l_組群 = [];
            foreach (var l_候補 in l_候補群.Where(x => l_動く端.Contains(x.A_端1) && l_動く端.Contains(x.A_端2)))
            {
                var (l_前, l_後) = (l_端群[l_候補.A_端1], l_端群[l_候補.A_端2 ^ 1]);
                if (Get_重なり(l_前, l_後) is var (l_長さ, l_違い群) && l_候補.A_長さの和 - l_長さ >= l_下 && l_候補.A_長さの和 - l_長さ <= l_上)
                {
                    l_候補.A_間 = string.Empty;
                    l_候補.A_重なり = l_長さ;
                    l_組群.Add(new 重なる組(l_候補, l_前, l_後, l_違い群));
                }
            }

            if (l_組群.Count == 0)
            {
                return p_配列群;
            }

            V_数える_リード(l_組群, p_リード列(), p_スレッド数);
            foreach (var l_組 in l_組群)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 端の重なり {l_組.A_重なり} bp ({l_組.A_前.Length} bp と {l_組.A_後.Length} bp、違い {l_組.A_違い群.Count}): 重なりの先を読むリード {l_組.A_先を読む数} 本のうち、合うもの {l_組.A_合う数} 本"));
            }

            _ = l_組群.RemoveAll(static x => x.A_合う数 < C_合うリードの割合 * x.A_先を読む数);
            while (l_組群.Count > 0)
            {
                // 食い違う塩基は、前の配列の側を直してから繋ぐ (後の配列は重なりの先だけを足す)
                var (l_直した長い群, l_直した端群) = (l_長い群.ToList(), l_端群.ToList());
                Dictionary<string, string> l_直した配列 = new(StringComparer.Ordinal);
                foreach (var l_組 in l_組群.Where(static x => x.A_違い群.Count > 0))
                {
                    var l_番号 = l_組.A_繋ぎ.A_端1 >> 1;
                    var l_塩基群 = l_直した端群[l_組.A_繋ぎ.A_端1].ToCharArray();
                    for (var l_番 = 0; l_番 < l_組.A_違い群.Count; l_番++)
                    {
                        if (l_組.A_後の数[l_番] > l_組.A_前の数[l_番])
                        {
                            l_塩基群[l_塩基群.Length - l_組.A_重なり + l_組.A_違い群[l_番]] = l_組.A_後[l_組.A_違い群[l_番]];
                        }
                    }

                    var l_直した = new string(l_塩基群);
                    l_直した端群[l_組.A_繋ぎ.A_端1] = l_直した;
                    l_直した端群[l_組.A_繋ぎ.A_端1 ^ 1] = Util.V_逆相補(l_直した);
                    l_直した長い群[l_番号] = l_直した端群[l_番号 * 2];
                    l_直した配列[l_長い群[l_番号]] = l_直した長い群[l_番号];
                }

                HashSet<PairLinkJoiner.候補> l_繋いだ組 = [];
                List<string> l_所 = [];
                var l_違いの表 = l_組群.ToDictionary(static x => x.A_繋ぎ, static x => x.A_違い群.Count);
                var l_結果 = PairLinkJoiner.Get_端を繋いだunitig群([.. p_配列群.Select(x => l_直した配列.GetValueOrDefault(x, x))], l_直した長い群, l_直した端群, [.. l_組群.Select(static x => x.A_繋ぎ)], p_k長, new(StringComparer.Ordinal), p_深さを測る, l_所, static x => $"リード対 {x.A_組数} 組が結ぶ", x => $"重なりの (違い {l_違いの表[x]} か所)", p_繋いだ組: l_繋いだ組);
                if (l_結果 is null)
                {
                    return p_配列群;
                }

                // 深さの決まりで繋がなかった組の塩基は、直さない
                if (l_組群.RemoveAll(x => x.A_違い群.Count > 0 && !l_繋いだ組.Contains(x.A_繋ぎ)) == 0)
                {
                    p_繋いだ所 = l_所;
                    return PairLinkJoiner.Get_含まれる小片を除いたunitig群(p_配列群, l_結果, p_k長);
                }
            }

            return p_配列群;

            // 続く配列のある端は、道が分かれているだけなので触らない
            bool Is繋いでよい(int p_端)
            {
                return (p_繋いでよい群 is null || p_繋いでよい群.Contains(l_長い群[p_端 >> 1])) && TipClipper.Get_続き(l_始まり, l_端群[p_端], p_k長).Count == 0;
            }
        }

        /// <summary>
        /// 前の配列の末尾と後の配列の頭の重なりを、長さが 1 通りに決まるときだけ返す
        /// </summary>
        /// <param name="p_前">前の配列</param>
        /// <param name="p_後">後の配列</param>
        /// <returns>重なりの長さと、重なりの頭から数えた食い違う位置 (決まらなければ null)</returns>
        public static (int A_長さ, List<int> A_違い群)? Get_重なり(string p_前, string p_後)
        {
            (int A_長さ, List<int> A_違い群)? l_結果 = null;
            for (var l_長さ = C_重なりの下限; l_長さ <= Math.Min(C_重なりの上限, Math.Min(p_前.Length, p_後.Length) - 1); l_長さ++)
            {
                List<int> l_違い群 = [];
                for (var l_位置 = 0; l_位置 < l_長さ && l_違い群.Count <= C_違いの上限; l_位置++)
                {
                    if (p_前[p_前.Length - l_長さ + l_位置] != p_後[l_位置])
                    {
                        l_違い群.Add(l_位置);
                    }
                }

                if (l_違い群.Count > C_違いの上限 || (l_違い群.Count > 0 && (l_長さ < C_違いのある重なりの下限 || l_違い群[0] < C_違いの外側の長さ || l_違い群[^1] >= l_長さ - C_違いの外側の長さ)))
                {
                    continue;
                }

                if (l_結果 is not null)
                {
                    return null;
                }

                l_結果 = (l_長さ, l_違い群);
            }

            return l_結果 is var (l_決まった長さ, _) && !Is繰り返し(p_後[..l_決まった長さ]) ? l_結果 : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 半分以下の長さの単位の繰り返しか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>繰り返しなら真</returns>
        private static bool Is繰り返し(string p_配列)
        {
            return Enumerable.Range(1, p_配列.Length / 2).Any(x => string.CompareOrdinal(p_配列, x, p_配列, 0, p_配列.Length - x) == 0);
        }

        /// <summary>
        /// 重なりの先を読むリードが相手の配列と合うかと、食い違う位置の塩基を数える
        /// </summary>
        /// <param name="p_組群">重なりの決まった端の組 (数をここに足す)</param>
        /// <param name="p_リード列">リードの塩基列</param>
        /// <param name="p_スレッド数">スレッド数</param>
        private static void V_数える_リード(List<重なる組> p_組群, IEnumerable<string> p_リード列, int p_スレッド数)
        {
            // 重なりのすぐ外の目印から、重なりを通って相手の側へ読む。相手の側からも同じように読む
            Dictionary<ulong, List<(重なる組 A_組, string A_先)>> l_外側 = new(KmerComparer.S_共通);
            Dictionary<ulong, List<(重なる組 A_組, int A_違いの番, bool A_Is前)>> l_違い = new(KmerComparer.S_共通);
            // 塩基の位置ごとに引くので、ないときに返す空の一覧は使い回す
            List<(重なる組 A_組, string A_先)> l_外側なし = [];
            List<(重なる組 A_組, int A_違いの番, bool A_Is前)> l_違いなし = [];
            foreach (var l_組 in p_組群)
            {
                V_足す_外側(l_組, l_組.A_前[..^l_組.A_重なり], l_組.A_後);
                V_足す_外側(l_組, Util.V_逆相補(l_組.A_後[l_組.A_重なり..]), Util.V_逆相補(l_組.A_前));
                for (var l_番 = 0; l_番 < l_組.A_違い群.Count; l_番++)
                {
                    var l_始め = l_組.A_違い群[l_番] - (C_目印の長さ / 2);
                    foreach (var (l_配列, l_Is前) in new[] { (l_組.A_前[^l_組.A_重なり..], true), (l_組.A_後, false), })
                    {
                        if (ReadStartCounter.Get_詰めた値(l_配列, l_始め, C_目印の長さ) is { } l_値)
                        {
                            V_足す(l_違い, l_値, (l_組, l_番, l_Is前));
                        }
                    }
                }
            }

            ReadPipeline.V_実行(p_スレッド数, p_スレッド数 * 1_024, p_リード列, (l_リード, _) =>
            {
                // 目印に当たるリードはわずかなので、逆相補の並びは当たったときだけ作る
                var (l_Is順, l_Is逆) = Get_目印の有無(l_リード);
                if (l_Is順)
                {
                    V_見る(l_リード);
                }

                if (l_Is逆)
                {
                    V_見る(Util.V_逆相補_曖昧塩基あり(l_リード));
                }
            });

            // リードの順向きと逆相補の向きに、目印のどれかがあるか
            (bool A_Is順, bool A_Is逆) Get_目印の有無(string p_リード)
            {
                const ulong l_マスク = (1UL << (2 * C_目印の長さ)) - 1UL;
                var (l_順の値, l_逆の値, l_続いた数, l_Is順, l_Is逆) = (0UL, 0UL, 0, false, false);
                foreach (var l_文字 in p_リード)
                {
                    var l_ID = Util.Get_塩基ID(l_文字);
                    if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        l_続いた数 = 0;
                        continue;
                    }

                    var l_値 = (ulong)(l_ID - Consts.塩基ID.A);
                    l_順の値 = ((l_順の値 << 2) | l_値) & l_マスク;
                    l_逆の値 = (l_逆の値 >> 2) | ((l_値 ^ 3UL) << (2 * (C_目印の長さ - 1)));
                    if (++l_続いた数 >= C_目印の長さ)
                    {
                        l_Is順 |= l_外側.ContainsKey(l_順の値) || l_違い.ContainsKey(l_順の値);
                        l_Is逆 |= l_外側.ContainsKey(l_逆の値) || l_違い.ContainsKey(l_逆の値);
                    }
                }

                return (l_Is順, l_Is逆);
            }

            void V_足す_外側(重なる組 p_組, string p_外, string p_先)
            {
                if (p_外.Length >= C_目印の長さ && ReadStartCounter.Get_詰めた値(p_外, p_外.Length - C_目印の長さ, C_目印の長さ) is { } l_値)
                {
                    V_足す(l_外側, l_値, (p_組, p_先));
                }
            }

            static void V_足す<T>(Dictionary<ulong, List<T>> p_表, ulong p_値, T p_項目)
            {
                if (!p_表.TryGetValue(p_値, out var l_一覧))
                {
                    p_表[p_値] = l_一覧 = [];
                }

                l_一覧.Add(p_項目);
            }

            void V_見る(string p_リード)
            {
                const ulong l_マスク = (1UL << (2 * C_目印の長さ)) - 1UL;
                var (l_値, l_続いた数) = (0UL, 0);
                for (var l_位置 = 0; l_位置 < p_リード.Length; l_位置++)
                {
                    var l_ID = Util.Get_塩基ID(p_リード[l_位置]);
                    if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        l_続いた数 = 0;
                        continue;
                    }

                    l_値 = ((l_値 << 2) | (uint)(l_ID - Consts.塩基ID.A)) & l_マスク;
                    if (++l_続いた数 < C_目印の長さ)
                    {
                        continue;
                    }

                    foreach (var (l_組, l_番, l_Is前) in l_違い.TryGetValue(l_値, out var l_違い一覧) ? l_違い一覧 : l_違いなし)
                    {
                        _ = Interlocked.Increment(ref (l_Is前 ? l_組.A_前の数 : l_組.A_後の数)[l_番]);
                    }

                    foreach (var (l_組, l_先) in l_外側.TryGetValue(l_値, out var l_外側一覧) ? l_外側一覧 : l_外側なし)
                    {
                        var l_長さ = Math.Min(p_リード.Length - l_位置 - 1, l_先.Length) - l_組.A_重なり;
                        if (l_長さ < C_先を読む長さ)
                        {
                            continue;
                        }

                        var l_違う数 = Enumerable.Range(l_組.A_重なり, l_長さ).Count(x => p_リード[l_位置 + 1 + x] != l_先[x]);
                        _ = Interlocked.Increment(ref l_組.A_先を読む数);
                        if (l_違う数 <= C_違ってよい割合 * l_長さ)
                        {
                            _ = Interlocked.Increment(ref l_組.A_合う数);
                        }
                    }
                }
            }
        }

        #endregion
    }
}
