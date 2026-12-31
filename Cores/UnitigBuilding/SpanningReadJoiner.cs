using System.Collections;
using Tsugiki.Commons;
using Tsugiki.Cores.LongRead;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 切れ目の両側の固有の配列を 1 本で含むリードで、切れた unitig どうしを繋ぐ
    /// </summary>
    /// <remarks>
    /// k-1 塩基より長く、リードより短い反復 (短い塩基の繰り返しなど) は k-mer のグラフではほどけず、本体がそこで切れる。
    /// 長い unitig の端の近くの、固有の C_錨の長さ 塩基をすべて錨にし、2 つの端の錨を両方含むリードを数える。
    /// 端の数塩基は少数派の塩基や読み誤りのことがあるので、間の配列は、最も多くのリードが使った錨の組の間で決める。
    /// 端から出るリードがほとんど同じ相手に着き、相手から見ても同じで、間の配列がリードの間で揃うときだけ繋ぐ。
    /// 潰れた反復の端では相手が 2 つに割れるので、繋がずに残る。間の配列が 2 通りに割れるとき (株の混ざり) も繋がない。
    /// ただし短い繰り返しの回数の違いは、PCR や読み誤りで揺れるので、最も多い長さで繋ぐ。
    /// 同じ塩基の長い連続の後などで読みが崩れたリードは、向こう側の錨を読めないだけなので、着かないリードに数えない。
    /// 崩れていないリードが、繋いだ配列にない同じ配列へ続くなら (リードより長い縦の繰り返しなど)、本物の別の道とみて繋がない。
    /// 相手が同じ配列の反対の端なら、同じ決まりで環に閉じる (2 本の環が共通の区間を持つゲノムなどで、継ぎ目だけが切れる)。
    /// k-mer のグラフには戻せない (反復の k-mer が 2 回通る) ので、組み上げた配列の上で繋ぐ。
    /// </remarks>
    internal static class SpanningReadJoiner
    {
        #region 定数

        /// <summary>
        /// 錨の長さ (1 つの ulong に収まる長さ)
        /// </summary>
        public const int C_錨の長さ = 31;

        /// <summary>
        /// 錨を探す、端からの距離の上限 (塩基)
        /// </summary>
        public const int C_端からの上限 = 200;

        /// <summary>
        /// 繋ぐ unitig の長さの下限 (k 長の倍数)
        /// </summary>
        public const int C_長さの倍数 = 3;

        /// <summary>
        /// 両端を結んで環に閉じる配列の長さの下限 (短い配列では、宿主の縦の繰り返しの 1 単位が環に見える)
        /// </summary>
        public const int C_環に閉じる最短 = 1_000;

        /// <summary>
        /// 繋ぐのに要る、両方の錨を含むリードの数の下限
        /// </summary>
        public const int C_リード数の下限 = 5;

        /// <summary>
        /// 繋ぐのに要る、両方の錨を含むリードの中での位置の種類の下限 (同じ断片の写しだけで決めない)
        /// </summary>
        public const int C_位置の種類の下限 = 3;

        /// <summary>
        /// 端から別の端に着いたリードのうち、同じ相手に着く割合の下限
        /// </summary>
        public const double C_相手の割合 = 0.9D;

        /// <summary>
        /// 相手の錨に届く長さがあるリードのうち、実際に着く割合の下限
        /// </summary>
        public const double C_着く割合 = 0.5D;

        /// <summary>
        /// 着かなかったリードを数える、続きの品質の中央値の下限 (これより低ければ読みが崩れたとみる)
        /// </summary>
        public const int C_続きの品質の下限 = 15;

        /// <summary>
        /// 着かなかったリードの続きを、繋いだ配列と違うとみる編集距離の割合の下限
        /// </summary>
        public const double C_違う続きの割合 = 0.2D;

        /// <summary>
        /// 着かなかったリードが同じ続きを共有するかを見る配列の長さ
        /// </summary>
        public const int C_続きの語の長さ = 21;

        /// <summary>
        /// 共有を見る配列に要る、3 塩基の並びの種類の下限 (同じ塩基の連続などを除く)
        /// </summary>
        public const int C_続きの語の種類の下限 = 8;

        /// <summary>
        /// 別の道とみる、同じ続きを共有するリードの数の下限
        /// </summary>
        public const int C_続きを共有する数の下限 = 3;

        /// <summary>
        /// 別の道とみる、同じ続きを共有するリードの割合の下限
        /// </summary>
        public const double C_続きを共有する割合 = 0.1D;

        /// <summary>
        /// 端ごとに、続きを覚えるリードの数の上限
        /// </summary>
        private const int C_覚える続きの数 = 1_000;

        /// <summary>
        /// 間の配列の、同じ長さのリードの多数決で要る割合 (届かない塩基があれば株の混ざりとみて繋がない)
        /// </summary>
        public const double C_多数決の割合 = 0.75D;

        /// <summary>
        /// 繰り返しの回数の違いとみる、長さの差の上限 (塩基)
        /// </summary>
        public const int C_繰り返しの差の上限 = 10;

        /// <summary>
        /// 短い unitig を、長い unitig と同じ所の少数派とみる、違う塩基の割合の上限
        /// </summary>
        public const double C_同じ所の違いの割合 = 0.05D;

        /// <summary>
        /// 端と重なる unitig をたどる数の上限
        /// </summary>
        private const int C_たどる数の上限 = 1_000;

        /// <summary>
        /// 端の組ごとに、間の配列を覚えるリードの数の上限
        /// </summary>
        private const int C_覚えるリード数 = 5_000;

        /// <summary>
        /// 錨かもしれない値を先に絞るビット表の大きさ (ビット数)
        /// </summary>
        private const int C_絞る表のビット = 24;

        /// <summary>
        /// 一度に並列に調べるリードの数
        /// </summary>
        private const int C_まとめる数 = 8_192;

        #endregion

        #region 内部クラス

        /// <summary>
        /// 端の組に着いたリードの集まり
        /// </summary>
        private sealed class 端の組
        {
            /// <summary>
            /// リードの数
            /// </summary>
            public int A_数 { get; set; }

            /// <summary>
            /// 番号の小さい端の錨の距離、大きい端の錨の距離、錨から錨までの配列 (番号の小さい端から出る向き) ごとの数
            /// </summary>
            public Dictionary<(int A_距離1, int A_距離2, string A_配列), int> A_間 { get; } = [];

            /// <summary>
            /// リードの中での錨の位置と向き
            /// </summary>
            public HashSet<(int A_位置, bool A_Is逆)> A_位置群 { get; } = [];
        }

        /// <summary>
        /// 繋ぐかを決める端の組
        /// </summary>
        /// <param name="A_端1">番号の小さい端</param>
        /// <param name="A_端2">番号の大きい端</param>
        /// <param name="A_組">リードの集まり</param>
        /// <param name="A_間">間の配列 (錨から錨まで。割れるなら null)</param>
        /// <param name="A_距離1">番号の小さい端の錨の距離</param>
        /// <param name="A_距離2">番号の大きい端の錨の距離</param>
        /// <param name="A_長さの割合">最も多い長さのリードの割合</param>
        /// <param name="A_見送る理由">着く割合のほかの、繋がない理由 (なければ null)</param>
        private sealed record 候補(int A_端1, int A_端2, 端の組 A_組, string? A_間, int A_距離1, int A_距離2, double A_長さの割合, string? A_見送る理由)
        {
            /// <summary>
            /// 端から端までの塩基数 (負なら重なり)
            /// </summary>
            public int A_端の間 => (this.A_間?.Length ?? 0) - this.A_距離1 - this.A_距離2 - (2 * C_錨の長さ);

            /// <summary>
            /// 最も多くのリードが使った錨の組での、錨から錨までの長さごとのリードの数 (多い順に 5 つまで。ログ用)
            /// </summary>
            /// <returns>長さ:数 の並び</returns>
            public string Get_長さの内訳()
            {
                var l_錨の組 = this.A_組.A_間.GroupBy(static x => (x.Key.A_距離1, x.Key.A_距離2)).OrderByDescending(static x => x.Sum(static y => y.Value)).ThenBy(static x => x.Key).First();
                return string.Join(' ', l_錨の組.GroupBy(static x => x.Key.A_配列.Length).Select(static x => (A_長さ: x.Key, A_数: x.Sum(static y => y.Value))).OrderByDescending(static x => x.A_数).ThenBy(static x => x.A_長さ).Take(5).Select(static x => $"{x.A_長さ}:{x.A_数}"));
            }

            /// <summary>
            /// 相手の錨の終わりまで届くのに要る、端を越えた長さ
            /// </summary>
            /// <param name="p_端">端の番号</param>
            /// <returns>塩基数</returns>
            public int Get_必要な長さ(int p_端)
            {
                return this.A_端の間 + (p_端 == this.A_端1 ? this.A_距離2 : this.A_距離1) + C_錨の長さ;
            }

            /// <summary>
            /// 着かなかったリードの数と比べて、十分に着くか
            /// </summary>
            /// <param name="p_着かない数">相手の錨に届く長さがあるのに着かなかったリードの数</param>
            /// <returns>着く割合が下限以上なら真</returns>
            public bool Is着く(int p_着かない数)
            {
                return this.A_組.A_数 >= C_着く割合 * (this.A_組.A_数 + p_着かない数);
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 切れ目をまたぐリードで unitig を繋ぐ
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_リード群">間引く前のリード</param>
        /// <param name="p_品質つきリード群">同じリードを品質つきで読み直す手段 (着かないリードが多い組があるときだけ呼ぶ)</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (錨から錨まで。どの配列に入ったかを数えるため)</param>
        /// <returns>繋いだ後の unitig 群 (序数順)。繋いだ所に丸ごと含まれる短い unitig は除く</returns>
        public static List<string> Get_繋いだunitig群(IReadOnlyList<string> p_unitig群, int p_k長, IEnumerable<string> p_リード群, Func<IEnumerable<(string A_配列, string A_クオリティ, int A_Phredオフセット)>> p_品質つきリード群, out List<string> p_繋いだ所)
        {
            p_繋いだ所 = [];
            var l_長い群 = p_unitig群.Where(x => x.Length >= C_長さの倍数 * p_k長 && !CircularGenomeResolver.Is環に閉じる(x, p_k長)).ToList();
            if (l_長い群.Count == 0 || (l_長い群.Count == 1 && l_長い群[0].Length < C_環に閉じる最短))
            {
                return [.. p_unitig群];
            }

            // 端の番号は、unitig の番号 × 2 (順の向きの末尾) と、× 2 + 1 (逆相補の末尾、つまり頭)
            var l_端群 = l_長い群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }).ToList();
            var l_錨 = Get_錨(l_端群, p_unitig群, p_k長);
            var l_絞る表 = Get_絞る表(l_錨);
            var (l_組群, l_着かない) = Get_端の組(l_端群.Count, l_錨, l_絞る表, p_リード群);
            var l_候補群 = Get_候補群(l_組群);
            var l_必要な長さ = Get_崩れを見る端(l_候補群, l_着かない, l_端群);
            var l_確かな数 = l_必要な長さ.Count == 0 ? [] : Get_確かな着かない数(l_必要な長さ, l_錨, l_絞る表, p_品質つきリード群());
            var l_繋ぎ = Get_繋ぎ(l_候補群, l_着かない, l_確かな数, l_端群);
            if (l_繋ぎ.Count == 0)
            {
                return [.. p_unitig群];
            }

            Dictionary<int, (int A_相手, int A_距離, int A_相手の距離, string A_間)> l_相手 = [];
            foreach (var (l_端1, l_端2, l_距離1, l_距離2, l_間) in l_繋ぎ)
            {
                l_相手[l_端1] = (l_端2, l_距離1, l_距離2, l_間);
                l_相手[l_端2] = (l_端1, l_距離2, l_距離1, Util.V_逆相補(l_間));
                p_繋いだ所.Add(l_間);
            }

            List<string> l_結果 = [];
            HashSet<int> l_使った = [];
            foreach (var (l_端1, l_端2, l_距離1, l_距離2, l_間) in l_繋ぎ.Where(static x => x.A_端2 == (x.A_端1 ^ 1)))
            {
                l_結果.Add(UnitigBuilder.Get_正規向き(Get_環に閉じた配列(l_端群[l_端1], l_距離1, l_距離2, l_間, p_k長)));
                _ = l_使った.Add(l_端1 >> 1);
            }

            // 頭に繋ぎのない所から、繋ぎを辿って 1 本にする (何本かを繋いで輪になる繋ぎは Get_繋ぎ で除いてある)
            for (var l_始め = 0; l_始め < l_端群.Count; l_始め++)
            {
                if (!l_相手.ContainsKey(l_始め) || l_相手.ContainsKey(l_始め ^ 1) || l_使った.Contains(l_始め >> 1))
                {
                    continue;
                }

                var l_端 = l_始め;
                var l_配列 = l_端群[l_端];
                _ = l_使った.Add(l_端 >> 1);
                while (l_相手.TryGetValue(l_端, out var l_次))
                {
                    l_配列 = l_配列[..(l_配列.Length - l_次.A_距離 - C_錨の長さ)] + l_次.A_間 + l_端群[l_次.A_相手 ^ 1][(l_次.A_相手の距離 + C_錨の長さ)..];
                    l_端 = l_次.A_相手 ^ 1;
                    _ = l_使った.Add(l_端 >> 1);
                }

                l_結果.Add(UnitigBuilder.Get_正規向き(l_配列));
            }

            var l_除く = l_使った.Select(x => l_長い群[x]).ToHashSet(StringComparer.Ordinal);
            var l_逆の結果 = l_結果.Select(Util.V_逆相補).ToList();
            l_結果.AddRange(p_unitig群.Where(x => !l_除く.Contains(x)
                && (x.Length >= C_長さの倍数 * p_k長 || !l_結果.Concat(l_逆の結果).Any(y => y.Contains(x, StringComparison.Ordinal)))).ToList());
            l_結果.Sort(StringComparer.Ordinal);
            return l_結果;
        }

        /// <summary>
        /// 長さの違う 2 つの配列が、短い繰り返しの回数だけの違いか
        /// </summary>
        /// <param name="p_配列1">配列</param>
        /// <param name="p_配列2">配列</param>
        /// <returns>差が C_繰り返しの差の上限 以下で、足りない塩基と同じ並びが短い方にももう 1 回分以上あれば真</returns>
        public static bool Is繰り返しの違い(string p_配列1, string p_配列2)
        {
            var (l_短い, l_長い) = p_配列1.Length <= p_配列2.Length ? (p_配列1, p_配列2) : (p_配列2, p_配列1);
            var l_差 = l_長い.Length - l_短い.Length;
            var l_前 = 0;
            while (l_前 < l_短い.Length && l_短い[l_前] == l_長い[l_前])
            {
                l_前++;
            }

            var l_後 = 0;
            while (l_後 < l_短い.Length && l_短い[^(l_後 + 1)] == l_長い[^(l_後 + 1)])
            {
                l_後++;
            }

            return l_差 is > 0 and <= C_繰り返しの差の上限 && l_前 + l_後 >= l_短い.Length + l_差;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 2 つの端が同じ配列の両端で、環に閉じてよい長さがあるか
        /// </summary>
        /// <param name="p_端1">端の番号</param>
        /// <param name="p_端2">端の番号</param>
        /// <param name="p_端群">端が末尾になる向きの unitig</param>
        /// <returns>環に閉じてよければ真</returns>
        private static bool Is両端を結べる(int p_端1, int p_端2, List<string> p_端群)
        {
            return p_端1 == (p_端2 ^ 1) && p_端群[p_端1].Length >= C_環に閉じる最短;
        }

        /// <summary>
        /// 両端を結んだ環を、1 周と、頭と同じ k-1 塩基で書く (グラフから取れる環と同じ形)
        /// </summary>
        /// <remarks>継ぎ目の近くは道が分かれているので、書き始めは元の配列の真ん中に置く (形を決めるとき、書き始めの分岐を調べる)</remarks>
        /// <param name="p_配列">端が末尾になる向きの配列</param>
        /// <param name="p_末尾の距離">末尾の側の錨の終わりから、末尾までの塩基数</param>
        /// <param name="p_頭の距離">頭の側の錨から、頭までの塩基数</param>
        /// <param name="p_間">末尾の側の錨から頭の側の錨までの配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>環に閉じた配列</returns>
        private static string Get_環に閉じた配列(string p_配列, int p_末尾の距離, int p_頭の距離, string p_間, int p_k長)
        {
            var l_真ん中 = p_配列.Length / 2;
            var l_一周 = p_配列[l_真ん中..(p_配列.Length - p_末尾の距離 - C_錨の長さ)] + p_間 + p_配列[(p_頭の距離 + C_錨の長さ)..l_真ん中];
            return l_一周 + l_一周[..(p_k長 - 1)];
        }

        /// <summary>
        /// 端の近くの、すべての unitig の中で 1 回しか出ない配列を錨にする
        /// </summary>
        /// <remarks>
        /// 縦に並んだ繰り返しの写しは短い unitig になることがあるので、短い unitig も数える。
        /// 端の k-1 塩基は、続く unitig (短ければその先の unitig も) の頭と同じ所を指すので、その重なりは写しとは数えない。
        /// 端の配列の内側に、わずかな違いだけで丸ごと収まる短い unitig は、同じ所の少数派や読み誤りなので数えない。
        /// </remarks>
        /// <param name="p_端群">端が末尾になる向きの、長い unitig</param>
        /// <param name="p_unitig群">すべての unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>詰めた値 (両方の向き) → 端の番号、錨の終わりから端までの塩基数、端へ向かう向きか</returns>
        private static Dictionary<ulong, (int A_端, int A_距離, bool A_Is外向き)> Get_錨(List<string> p_端群, IReadOnlyList<string> p_unitig群, int p_k長)
        {
            Dictionary<ulong, (int A_端, int A_距離, int A_回数)> l_候補 = new(KmerComparer.S_共通);
            for (var l_端 = 0; l_端 < p_端群.Count; l_端++)
            {
                // 両端の錨が重ならないよう、真ん中までにする
                var l_配列 = p_端群[l_端];
                var l_始め = Math.Max(l_配列.Length - C_端からの上限 - C_錨の長さ, (l_配列.Length + 1) / 2);
                foreach (var (l_値, l_位置) in Get_値群(l_配列[l_始め..]))
                {
                    l_候補[l_値] = (l_端, l_配列.Length - l_始め - l_位置 - C_錨の長さ, 0);
                }
            }

            // 両方の向きの配列を数えるので、固有なら 1 回だけ出る
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, p_k長);
            var l_重なる所 = p_端群.Select(x => Get_重なる所(x, l_始まり, p_k長)).ToList();
            foreach (var l_配列 in p_unitig群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }))
            {
                foreach (var (l_値, l_位置) in Get_値群(l_配列))
                {
                    if (!l_候補.TryGetValue(l_値, out var l_錨))
                    {
                        continue;
                    }

                    var l_頭の位置 = p_端群[l_錨.A_端].Length - l_錨.A_距離 - C_錨の長さ - l_位置;
                    if (!l_重なる所[l_錨.A_端].Contains((l_配列, l_頭の位置)) && !Is同じ所の写し(l_配列, p_端群[l_錨.A_端], l_頭の位置))
                    {
                        l_候補[l_値] = l_錨 with { A_回数 = l_錨.A_回数 + 1 };
                    }
                }
            }

            Dictionary<ulong, (int A_端, int A_距離, bool A_Is外向き)> l_結果 = new(KmerComparer.S_共通);
            foreach (var (l_値, (l_端, l_距離, l_回数)) in l_候補)
            {
                if (l_回数 != 1)
                {
                    continue;
                }

                l_結果[l_値] = (l_端, l_距離, true);
                var l_始め = p_端群[l_端].Length - l_距離 - C_錨の長さ;
                l_結果[ReadStartCounter.Get_詰めた値(Util.V_逆相補(p_端群[l_端].Substring(l_始め, C_錨の長さ)), 0, C_錨の長さ)!.Value] = (l_端, l_距離, false);
            }

            return l_結果;
        }

        /// <summary>
        /// 端から先へグラフをたどり、端の配列と重なる unitig を集める
        /// </summary>
        /// <param name="p_端">端が末尾になる向きの unitig</param>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>重なる unitig (その向き) と、その頭にあたる端の配列の上の位置</returns>
        private static HashSet<(string A_配列, int A_頭の位置)> Get_重なる所(string p_端, Dictionary<string, List<string>> p_始まり, int p_k長)
        {
            HashSet<(string A_配列, int A_頭の位置)> l_結果 = [];
            var l_待ち = new Queue<(string A_配列, int A_末尾の位置)>([(p_端, p_端.Length)]);
            while (l_待ち.TryDequeue(out var l_今) && l_結果.Count < C_たどる数の上限)
            {
                // 次の unitig の頭が端より先なら、端の配列とは重ならない
                var l_頭の位置 = l_今.A_末尾の位置 - (p_k長 - 1);
                if (l_頭の位置 >= p_端.Length)
                {
                    continue;
                }

                foreach (var l_次 in TipClipper.Get_続き(p_始まり, l_今.A_配列, p_k長))
                {
                    if (l_結果.Add((l_次, l_頭の位置)))
                    {
                        l_待ち.Enqueue((l_次, l_頭の位置 + l_次.Length));
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 短い配列が、長い配列の決まった位置に、わずかな違いだけで丸ごと収まるか (長い配列そのものは除く)
        /// </summary>
        /// <param name="p_短い">短い配列</param>
        /// <param name="p_長い">長い配列</param>
        /// <param name="p_始まり">短い配列の頭にあたる、長い配列の上の位置</param>
        /// <returns>収まるなら真</returns>
        public static bool Is同じ所の写し(string p_短い, string p_長い, int p_始まり)
        {
            if (p_短い.Length >= p_長い.Length || p_始まり < 0 || p_始まり + p_短い.Length > p_長い.Length)
            {
                return false;
            }

            var l_違い = 0;
            for (var l_位置 = 0; l_位置 < p_短い.Length; l_位置++)
            {
                l_違い += p_短い[l_位置] == p_長い[p_始まり + l_位置] ? 0 : 1;
            }

            return l_違い <= C_同じ所の違いの割合 * p_短い.Length;
        }

        /// <summary>
        /// 端の組ごとに、両方の錨を含むリードを集める
        /// </summary>
        /// <param name="p_端の数">端の数</param>
        /// <param name="p_錨">錨の表</param>
        /// <param name="p_絞る表">錨かもしれない値を先に絞る表</param>
        /// <param name="p_リード群">リード</param>
        /// <returns>端の組ごとの集まりと、端ごとの、別の端に着かなかったリードの、端を越えた長さ (届かなければ負) ごとの数</returns>
        private static (Dictionary<(int A_端1, int A_端2), 端の組> A_組群, Dictionary<int, int>[] A_着かない) Get_端の組(int p_端の数, Dictionary<ulong, (int A_端, int A_距離, bool A_Is外向き)> p_錨, BitArray p_絞る表, IEnumerable<string> p_リード群)
        {
            Dictionary<(int A_端1, int A_端2), 端の組> l_組群 = [];
            var l_着かない = Enumerable.Range(0, p_端の数).Select(static _ => new Dictionary<int, int>()).ToArray();
            foreach (var (l_リード, l_当たり群) in p_リード群.Chunk(C_まとめる数).SelectMany(x => Get_当たり群(x, static y => y, p_錨, p_絞る表)))
            {
                V_たどる(l_当たり群, l_リード.Length, V_足す_着いた, (x, _, y, _) => l_着かない[x][y] = l_着かない[x].GetValueOrDefault(y) + 1);

                void V_足す_着いた((int A_端, int A_距離, int A_位置) p_元, (int A_端, int A_距離, int A_位置) p_先)
                {
                    var l_Is逆 = p_元.A_端 > p_先.A_端;
                    var l_鍵 = l_Is逆 ? (p_先.A_端, p_元.A_端) : (p_元.A_端, p_先.A_端);
                    if (!l_組群.TryGetValue(l_鍵, out var l_組))
                    {
                        l_組 = new 端の組();
                        l_組群[l_鍵] = l_組;
                    }

                    if (l_組.A_数++ < C_覚えるリード数)
                    {
                        var l_間 = l_リード[p_元.A_位置..(p_先.A_位置 + C_錨の長さ)];
                        var l_間の鍵 = l_Is逆 ? (p_先.A_距離, p_元.A_距離, Util.V_逆相補_曖昧塩基あり(l_間)) : (p_元.A_距離, p_先.A_距離, l_間);
                        l_組.A_間[l_間の鍵] = l_組.A_間.GetValueOrDefault(l_間の鍵) + 1;
                        _ = l_組.A_位置群.Add((p_元.A_位置 + p_元.A_距離, l_Is逆));
                    }
                }
            }

            return (l_組群, l_着かない);
        }

        /// <summary>
        /// リードの中の錨を順にたどり、別の端に着いた組と、着かなかった端を知らせる
        /// </summary>
        /// <param name="p_当たり群">出る順の錨と位置</param>
        /// <param name="p_リード長">リードの長さ</param>
        /// <param name="p_着いた">端から出る錨と、別の端から入ってくる錨を受け取る処理</param>
        /// <param name="p_着かない">端の番号、リードの中での端の位置、端を越えた長さ (届かなければ負)、リードの頭の側へ越えたかを受け取る処理</param>
        private static void V_たどる(List<((int A_端, int A_距離, bool A_Is外向き) A_錨, int A_位置)> p_当たり群, int p_リード長, Action<(int A_端, int A_距離, int A_位置), (int A_端, int A_距離, int A_位置)> p_着いた, Action<int, int, int, bool> p_着かない)
        {
            // 端へ向かう錨のうち最後のもの (端にいちばん近い) と、その次に出る、別の端から入ってくる錨の組を見る
            (int A_端, int A_距離, int A_位置)? l_出た = null;
            int? l_入った端 = null;
            foreach (var (l_錨, l_位置) in p_当たり群)
            {
                if (l_錨.A_Is外向き)
                {
                    if (l_出た is { } l_前 && l_前.A_端 != l_錨.A_端)
                    {
                        V_知らせる_先へ(l_前, l_位置);
                    }

                    l_出た = (l_錨.A_端, l_錨.A_距離, l_位置);
                    continue;
                }

                // 同じ端から入ってくる 2 つ目からの錨は、もう数えた
                if (l_出た is not { } l_元)
                {
                    if (l_入った端 != l_錨.A_端)
                    {
                        p_着かない(l_錨.A_端, l_位置 - l_錨.A_距離, l_位置 - l_錨.A_距離, true);
                    }

                    l_入った端 = l_錨.A_端;
                    continue;
                }

                p_着いた(l_元, (l_錨.A_端, l_錨.A_距離, l_位置));
                l_出た = null;
                l_入った端 = l_錨.A_端;
            }

            if (l_出た is { } l_残り)
            {
                V_知らせる_先へ(l_残り, p_リード長);
            }

            void V_知らせる_先へ((int A_端, int A_距離, int A_位置) p_元, int p_終わり)
            {
                var l_端の位置 = p_元.A_位置 + C_錨の長さ + p_元.A_距離;
                p_着かない(p_元.A_端, l_端の位置, p_終わり - l_端の位置, false);
            }
        }

        /// <summary>
        /// 着かなかったリードのうち、続きの品質が低くないものを端ごとに数える
        /// </summary>
        /// <param name="p_必要な長さ">調べる端と、相手の錨の終わりまで届くのに要る長さ</param>
        /// <param name="p_錨">錨の表</param>
        /// <param name="p_絞る表">錨かもしれない値を先に絞る表</param>
        /// <param name="p_リード群">リードの塩基列、クオリティ、Phred オフセット</param>
        /// <returns>端ごとの数と、端から先の続き (端から出る向き)</returns>
        private static Dictionary<int, (int A_数, List<string> A_続き群)> Get_確かな着かない数(Dictionary<int, int> p_必要な長さ, Dictionary<ulong, (int A_端, int A_距離, bool A_Is外向き)> p_錨, BitArray p_絞る表, IEnumerable<(string A_配列, string A_クオリティ, int A_Phredオフセット)> p_リード群)
        {
            var l_結果 = p_必要な長さ.Keys.ToDictionary(static x => x, static _ => (A_数: 0, A_続き群: new List<string>()));
            foreach (var (l_リード, l_当たり群) in p_リード群.Chunk(C_まとめる数).SelectMany(x => Get_当たり群(x, static y => y.A_配列, p_錨, p_絞る表)))
            {
                V_たどる(l_当たり群, l_リード.A_配列.Length, static (_, _) => { }, (p_端, p_位置, p_長さ, p_Is頭の側) =>
                {
                    // 相手の錨が端より手前で終わるなら、見る続きがないので数える
                    if (p_必要な長さ.TryGetValue(p_端, out var l_要る) && p_長さ >= l_要る
                        && (l_要る <= 0 || !Is崩れた(l_リード.A_クオリティ.AsSpan(p_Is頭の側 ? p_位置 - l_要る : p_位置, l_要る), l_リード.A_Phredオフセット)))
                    {
                        var (l_数, l_続き群) = l_結果[p_端];
                        l_結果[p_端] = (l_数 + 1, l_続き群);
                        if (p_長さ > 0 && l_続き群.Count < C_覚える続きの数)
                        {
                            l_続き群.Add(p_Is頭の側 ? Util.V_逆相補_曖昧塩基あり(l_リード.A_配列[..p_位置]) : l_リード.A_配列[p_位置..]);
                        }
                    }
                });
            }

            return l_結果;
        }

        /// <summary>
        /// 着かなかったリードが、繋いだ配列にない同じ続きを共有しているか
        /// </summary>
        /// <param name="p_続き群">着かなかったリードの、端から先の続き</param>
        /// <param name="p_繋いだ続き">繋いだときの、端から先の配列</param>
        /// <returns>繋いだ配列と大きく違う続きのうち、同じ語を持つものが下限以上あれば真 (本物の別の道)</returns>
        public static bool Is別の道がある(IReadOnlyList<string> p_続き群, string p_繋いだ続き)
        {
            var l_違う群 = p_続き群.Where(x =>
            {
                var l_長さ = Math.Min(x.Length, p_繋いだ続き.Length);
                return ReadAligner.Get_編集距離(x.AsSpan(0, l_長さ), p_繋いだ続き.AsSpan(0, l_長さ)) >= C_違う続きの割合 * l_長さ;
            }).ToList();

            // 同じ塩基の連続の数は読みで揺れるので、1 塩基に縮めて比べる
            var l_繋いだ語 = Get_語群(p_繋いだ続き).ToHashSet(StringComparer.Ordinal);
            var l_下限 = Math.Max(C_続きを共有する数の下限, C_続きを共有する割合 * l_違う群.Count);
            return l_違う群.SelectMany(static x => Get_語群(x).Distinct(StringComparer.Ordinal)).Where(x => !l_繋いだ語.Contains(x)).CountBy(static x => x, StringComparer.Ordinal)
                .Any(x => x.Value >= l_下限 && Enumerable.Range(0, C_続きの語の長さ - 2).Select(y => x.Key.Substring(y, 3)).Distinct(StringComparer.Ordinal).Count() >= C_続きの語の種類の下限);

            static IEnumerable<string> Get_語群(string p_配列)
            {
                var l_縮めた = string.Concat(p_配列.Where((x, y) => y == 0 || p_配列[y - 1] != x));
                return Enumerable.Range(0, Math.Max(0, l_縮めた.Length - C_続きの語の長さ + 1)).Select(x => l_縮めた.Substring(x, C_続きの語の長さ));
            }
        }

        /// <summary>
        /// 品質の中央値が下限に届かないか
        /// </summary>
        /// <param name="p_クオリティ">クオリティの文字列 (空なら崩れたとはみない)</param>
        /// <param name="p_Phredオフセット">Phred オフセット</param>
        /// <returns>下限より低い塩基が半分を超えれば真</returns>
        private static bool Is崩れた(ReadOnlySpan<char> p_クオリティ, int p_Phredオフセット)
        {
            var l_低い数 = 0;
            foreach (var l_文字 in p_クオリティ)
            {
                l_低い数 += l_文字 - p_Phredオフセット < C_続きの品質の下限 ? 1 : 0;
            }

            return l_低い数 * 2 > p_クオリティ.Length;
        }

        /// <summary>
        /// 錨かもしれない値を先に絞る表を作る
        /// </summary>
        /// <param name="p_錨">錨の表</param>
        /// <returns>ビット表</returns>
        private static BitArray Get_絞る表(Dictionary<ulong, (int A_端, int A_距離, bool A_Is外向き)> p_錨)
        {
            var l_絞る表 = new BitArray(1 << C_絞る表のビット);
            foreach (var l_値 in p_錨.Keys)
            {
                l_絞る表[Get_絞る値(l_値)] = true;
            }

            return l_絞る表;
        }

        /// <summary>
        /// 錨を含むリードと、その錨を選ぶ (並列に調べ、リードの順に返す)
        /// </summary>
        /// <typeparam name="T">リードの型</typeparam>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_塩基列">リードから塩基列を取り出す処理</param>
        /// <param name="p_錨">錨の表</param>
        /// <param name="p_絞る表">錨かもしれない値を先に絞る表</param>
        /// <returns>錨を含むリードと、出る順の錨と位置</returns>
        private static List<(T A_リード, List<((int A_端, int A_距離, bool A_Is外向き) A_錨, int A_位置)> A_当たり群)> Get_当たり群<T>(T[] p_リード群, Func<T, string> p_塩基列, Dictionary<ulong, (int A_端, int A_距離, bool A_Is外向き)> p_錨, BitArray p_絞る表)
        {
            var l_当たり = new List<((int A_端, int A_距離, bool A_Is外向き) A_錨, int A_位置)>?[p_リード群.Length];
            _ = Parallel.For(0, p_リード群.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_番 =>
            {
                var l_値 = 0UL;
                var l_続いた数 = 0;
                var l_リード = p_塩基列(p_リード群[l_番]);
                for (var l_位置 = 0; l_位置 < l_リード.Length; l_位置++)
                {
                    if (Is足せる(l_リード[l_位置], ref l_値, ref l_続いた数) && p_絞る表[Get_絞る値(l_値)] && p_錨.TryGetValue(l_値, out var l_錨))
                    {
                        (l_当たり[l_番] ??= []).Add((l_錨, l_位置 - C_錨の長さ + 1));
                    }
                }
            });
            return [.. Enumerable.Range(0, p_リード群.Length).Where(x => l_当たり[x] is not null).Select(x => (p_リード群[x], l_当たり[x]!))];
        }

        /// <summary>
        /// リードの足りる端の組ごとに、間の配列と、着く割合のほかの繋がない理由を決める
        /// </summary>
        /// <param name="p_組群">端の組ごとのリードの集まり</param>
        /// <returns>候補 (リードの多い順)</returns>
        private static List<候補> Get_候補群(Dictionary<(int A_端1, int A_端2), 端の組> p_組群)
        {
            Dictionary<int, int> l_合計 = [];
            foreach (var ((l_端1, l_端2), l_組) in p_組群)
            {
                foreach (var l_端 in new[] { l_端1, l_端2, }.Distinct())
                {
                    l_合計[l_端] = l_合計.GetValueOrDefault(l_端) + l_組.A_数;
                }
            }

            List<候補> l_結果 = [];
            foreach (var ((l_端1, l_端2), l_組) in p_組群.Where(static x => x.Value.A_数 >= C_リード数の下限).OrderByDescending(static x => x.Value.A_数).ThenBy(static x => x.Key))
            {
                var l_間 = Get_間の配列(l_組, out var l_距離1, out var l_距離2, out var l_長さの割合);
                var l_見送る理由 = l_組.A_位置群.Count < C_位置の種類の下限 ? "リードの位置が偏る"
                    : l_組.A_数 < C_相手の割合 * Math.Max(l_合計[l_端1], l_合計[l_端2]) ? "相手が割れる"
                    : l_間 is null ? "間の配列が割れる"
                    : null;
                l_結果.Add(new 候補(l_端1, l_端2, l_組, l_間, l_距離1, l_距離2, l_長さの割合, l_見送る理由));
            }

            return l_結果;
        }

        /// <summary>
        /// 着く割合だけが足りない候補の、足りない端を選ぶ (相手の割合の下限により、1 つの端に候補は 1 つしかない)
        /// </summary>
        /// <param name="p_候補群">候補</param>
        /// <param name="p_着かない">端ごとの、別の端に着かなかったリードの、端を越えた長さごとの数</param>
        /// <param name="p_端群">端が末尾になる向きの unitig</param>
        /// <returns>端の番号と、相手の錨の終わりまで届くのに要る長さ</returns>
        private static Dictionary<int, int> Get_崩れを見る端(List<候補> p_候補群, Dictionary<int, int>[] p_着かない, List<string> p_端群)
        {
            Dictionary<int, int> l_結果 = [];
            foreach (var l_候補 in p_候補群.Where(x => x.A_見送る理由 is null && (x.A_端1 >> 1 != x.A_端2 >> 1 || Is両端を結べる(x.A_端1, x.A_端2, p_端群))))
            {
                foreach (var l_端 in new[] { l_候補.A_端1, l_候補.A_端2, })
                {
                    if (!l_候補.Is着く(Get_着かない数(p_着かない[l_端], l_候補.Get_必要な長さ(l_端))))
                    {
                        l_結果[l_端] = l_候補.Get_必要な長さ(l_端);
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 端を越えた長さが足りるのに着かなかったリードの数
        /// </summary>
        /// <param name="p_長さごとの数">端を越えた長さごとの数</param>
        /// <param name="p_必要な長さ">相手の錨の終わりまで届くのに要る長さ</param>
        /// <returns>リードの数</returns>
        private static int Get_着かない数(Dictionary<int, int> p_長さごとの数, int p_必要な長さ)
        {
            return p_長さごとの数.Where(x => x.Key >= p_必要な長さ).Sum(static x => x.Value);
        }

        /// <summary>
        /// 繋ぐ端の組を選ぶ
        /// </summary>
        /// <param name="p_候補群">候補 (リードの多い順)</param>
        /// <param name="p_着かない">端ごとの、別の端に着かなかったリードの、端を越えた長さごとの数</param>
        /// <param name="p_確かな数">読みの崩れたリードを除いて数え直した端の、着かなかったリードの数と、その続き</param>
        /// <param name="p_端群">端が末尾になる向きの unitig</param>
        /// <returns>繋ぐ端の組、それぞれの錨の距離、間の配列 (錨から錨まで)</returns>
        private static List<(int A_端1, int A_端2, int A_距離1, int A_距離2, string A_間)> Get_繋ぎ(List<候補> p_候補群, Dictionary<int, int>[] p_着かない, Dictionary<int, (int A_数, List<string> A_続き群)> p_確かな数, List<string> p_端群)
        {
            var l_親 = Enumerable.Range(0, p_着かない.Length).ToArray();
            List<(int A_端1, int A_端2, int A_距離1, int A_距離2, string A_間)> l_結果 = [];
            foreach (var l_元の候補 in p_候補群)
            {
                var l_候補 = p_確かな数.ContainsKey(l_元の候補.A_端1) || p_確かな数.ContainsKey(l_元の候補.A_端2) ? Get_長さを決め直した候補(l_元の候補) : l_元の候補;

                // もう繋がったものどうしを繋ぐと輪になるので繋がない。同じ unitig の両端は、長ければ環に閉じる
                var (l_端1, l_端2, l_数) = (l_候補.A_端1, l_候補.A_端2, l_候補.A_組.A_数);
                var (l_根1, l_根2) = (Get_根(l_端1 >> 1), Get_根(l_端2 >> 1));
                var l_Is環 = Is両端を結べる(l_端1, l_端2, p_端群);
                var l_見送る理由 = l_根1 == l_根2 && !l_Is環 ? "同じ配列の両端か輪になる"
                    : l_候補.A_見送る理由 ?? (!Is着く(l_端1) || !Is着く(l_端2) ? "着かないリードが多い"
                        : Has別の道(l_端1) || Has別の道(l_端2) ? "別の配列へ続くリードがある"
                        : null);
                if (l_見送る理由 is not null || l_候補.A_間 is not { } l_間)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 切れ目をまたぐリード {l_数} 本があるが繋がない ({l_見送る理由}): 端 {l_端1} と {l_端2} (長さ {p_端群[l_端1].Length} と {p_端群[l_端2].Length}, 着かない {Get_着かない数(p_着かない[l_端1], l_元の候補.Get_必要な長さ(l_端1))} と {Get_着かない数(p_着かない[l_端2], l_元の候補.Get_必要な長さ(l_端2))}, 間の長さごとの数 {l_候補.Get_長さの内訳()})"));
                    continue;
                }

                l_親[l_根2] = l_根1;
                l_結果.Add((l_端1, l_端2, l_候補.A_距離1, l_候補.A_距離2, l_間));
                Logger.V_出力(メッセージID.リードで繋いだ, l_数, l_候補.A_端の間, l_候補.A_長さの割合 * 100D);
                if (l_Is環)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 上の切れ目は同じ配列 ({p_端群[l_端1].Length} bp) の両端なので、環に閉じた (1 周 {p_端群[l_端1].Length + l_候補.A_端の間} bp)"));
                }

                foreach (var l_端 in new[] { l_端1, l_端2, }.Where(p_確かな数.ContainsKey))
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 着かないリード {Get_着かない数(p_着かない[l_端], l_元の候補.Get_必要な長さ(l_端))} 本のうち、続きの品質が低くない {p_確かな数[l_端].A_数} 本だけを数えて繋いだ: 端 {l_端1} と {l_端2}"));
                }

                // 相手の錨の終わりまで届く長さがあるのに着かなかったリードと比べる
                bool Is着く(int p_端)
                {
                    return l_候補.Is着く(p_確かな数.TryGetValue(p_端, out var l_確か) ? l_確か.A_数 : Get_着かない数(p_着かない[p_端], l_元の候補.Get_必要な長さ(p_端)));
                }

                // 読みの崩れたリードを除いて初めて足りる端では、残りのリードが別の配列へそろって続かないかを見る
                bool Has別の道(int p_端)
                {
                    if (!p_確かな数.TryGetValue(p_端, out var l_確か))
                    {
                        return false;
                    }

                    var (l_間, l_距離, l_相手, l_相手の距離) = p_端 == l_端1 ? (l_候補.A_間!, l_候補.A_距離1, l_端2, l_候補.A_距離2) : (Util.V_逆相補(l_候補.A_間!), l_候補.A_距離2, l_端1, l_候補.A_距離1);
                    var l_続き = (l_間 + p_端群[l_相手 ^ 1][(l_相手の距離 + C_錨の長さ)..])[(C_錨の長さ + l_距離)..];
                    return Is別の道がある(l_確か.A_続き群, l_続き);
                }
            }

            return l_結果;

            int Get_根(int p_番号)
            {
                while (l_親[p_番号] != p_番号)
                {
                    p_番号 = l_親[p_番号];
                }

                return p_番号;
            }
        }

        /// <summary>
        /// 端から端までの長さを、錨の組によらず、両方の錨を含むリード全部の最も多い長さに決め直す
        /// </summary>
        /// <remarks>
        /// 読みの崩れやすい所では、同じ塩基の連続の数が揺れる。1 つの錨の組だけでは、リードが少なく多数を誤ることがある。
        /// </remarks>
        /// <param name="p_候補">候補</param>
        /// <returns>決め直した候補 (最も多い長さで塩基が割れるなら、元のまま)</returns>
        private static 候補 Get_長さを決め直した候補(候補 p_候補)
        {
            if (p_候補.A_見送る理由 is not null)
            {
                return p_候補;
            }

            var l_長さ別 = p_候補.A_組.A_間.GroupBy(static x => x.Key.A_配列.Length - x.Key.A_距離1 - x.Key.A_距離2)
                .Select(static x => (A_長さ: x.Key, A_数: x.Sum(static y => y.Value), A_群: x.ToList())).OrderByDescending(static x => x.A_数).ThenBy(static x => x.A_長さ).ToList();
            var l_最多 = l_長さ別[0];
            if (l_最多.A_長さ == p_候補.A_端の間 + (2 * C_錨の長さ))
            {
                return p_候補;
            }

            var l_組 = new 端の組();
            foreach (var (l_鍵, l_数) in l_最多.A_群)
            {
                l_組.A_間[l_鍵] = l_数;
            }

            return Get_間の配列(l_組, out var l_距離1, out var l_距離2, out _) is { } l_間
                ? p_候補 with { A_間 = l_間, A_距離1 = l_距離1, A_距離2 = l_距離2, A_長さの割合 = (double)l_最多.A_数 / l_長さ別.Sum(static x => x.A_数) }
                : p_候補;
        }

        /// <summary>
        /// 最も多くのリードが使った錨の組で、最も多い長さの多数決の配列を作る
        /// </summary>
        /// <param name="p_組">端の組のリードの集まり</param>
        /// <param name="p_距離1">番号の小さい端の錨の距離</param>
        /// <param name="p_距離2">番号の大きい端の錨の距離</param>
        /// <param name="p_長さの割合">その錨の組の、最も多い長さのリードの割合</param>
        /// <returns>間の配列 (塩基が割れるか、繰り返しの回数でない長さの違いが多ければ null)</returns>
        private static string? Get_間の配列(端の組 p_組, out int p_距離1, out int p_距離2, out double p_長さの割合)
        {
            var l_錨の組 = p_組.A_間.GroupBy(static x => (x.Key.A_距離1, x.Key.A_距離2)).OrderByDescending(static x => x.Sum(static y => y.Value)).ThenBy(static x => x.Key).First();
            (p_距離1, p_距離2) = l_錨の組.Key;
            var l_長さ別 = l_錨の組.Select(static x => (A_配列: x.Key.A_配列, A_数: x.Value)).GroupBy(static x => x.A_配列.Length).Select(static x => (A_長さ: x.Key, A_数: x.Sum(static y => y.A_数), A_配列群: x.ToList())).OrderByDescending(static x => x.A_数).ThenBy(static x => x.A_長さ).ToList();
            var l_総数 = l_長さ別.Sum(static x => x.A_数);
            p_長さの割合 = (double)l_長さ別[0].A_数 / l_総数;
            var l_最良 = Get_多数決(l_長さ別[0].A_長さ, l_長さ別[0].A_配列群, C_多数決の割合);
            if (l_最良 is null)
            {
                return null;
            }

            // 少しずつ何通りにも割れることがあるので、繰り返しの回数で説明できない長さのリードは合わせて比べる
            var l_違う長さの数 = l_長さ別.Skip(1).Where(x => Get_多数決(x.A_長さ, x.A_配列群, 0D) is not { } l_配列 || !Is繰り返しの違い(l_最良, l_配列)).Sum(static x => x.A_数);
            return l_違う長さの数 <= (1D - C_多数決の割合) * l_総数 ? l_最良 : null;

            static string? Get_多数決(int p_長さ, List<(string A_配列, int A_数)> p_配列群, double p_割合)
            {
                var l_数 = p_配列群.Sum(static x => x.A_数);
                var l_塩基群 = new char[p_長さ];
                for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
                {
                    var (l_塩基, l_票) = Consts.塩基文字.Select(x => (x, p_配列群.Where(y => y.A_配列[l_位置] == x).Sum(static y => y.A_数))).MaxBy(static x => x.Item2);
                    if (l_票 == 0 || l_票 < p_割合 * l_数)
                    {
                        return null;
                    }

                    l_塩基群[l_位置] = l_塩基;
                }

                return new string(l_塩基群);
            }
        }

        /// <summary>
        /// 配列の中の、錨の長さの塩基を詰めた値と始まりの位置 (A/C/G/T 以外を含む所は飛ばす)
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <returns>詰めた値と位置</returns>
        private static IEnumerable<(ulong A_値, int A_位置)> Get_値群(string p_配列)
        {
            var l_値 = 0UL;
            var l_続いた数 = 0;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                if (Is足せる(p_配列[l_位置], ref l_値, ref l_続いた数))
                {
                    yield return (l_値, l_位置 - C_錨の長さ + 1);
                }
            }
        }

        /// <summary>
        /// 詰めた値に 1 塩基足す
        /// </summary>
        /// <param name="p_塩基">塩基</param>
        /// <param name="p_値">詰めた値</param>
        /// <param name="p_続いた数">A/C/G/T が続いた数</param>
        /// <returns>錨の長さまで A/C/G/T が続いていれば真</returns>
        private static bool Is足せる(char p_塩基, ref ulong p_値, ref int p_続いた数)
        {
            const ulong c_覆い = (1UL << (2 * C_錨の長さ)) - 1UL;
            var l_ID = Util.Get_塩基ID(p_塩基);
            if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
            {
                p_続いた数 = 0;
                return false;
            }

            p_値 = ((p_値 << 2) | (uint)(l_ID - 1)) & c_覆い;
            return ++p_続いた数 >= C_錨の長さ;
        }

        /// <summary>
        /// 詰めた値を、絞る表の位置にする
        /// </summary>
        /// <param name="p_値">詰めた値</param>
        /// <returns>位置</returns>
        private static int Get_絞る値(ulong p_値)
        {
            return (int)(unchecked(p_値 * 0x9E37_79B9_7F4A_7C15UL) >> (64 - C_絞る表のビット));
        }

        #endregion
    }
}
