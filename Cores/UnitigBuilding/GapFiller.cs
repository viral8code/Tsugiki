using System.Text;
using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// カットオフに届かない浅い所で切れた行き止まりの端どうしを、控えの k-mer を辿って埋める
    /// </summary>
    /// <remarks>
    /// 浅いアンプリコンや深さの谷では、リードはあっても k-mer がカットオフに届かず、本体が切れる。
    /// カットオフを全体で下げると、深い所の読み誤りの k-mer まで入って本体が細かく切れるので、行き止まりの間だけで浅い k-mer を使う。
    /// 行き止まりから控えの k-mer を 1 塩基ずつ辿り、着く相手 (別の unitig の、入口のない端) が 1 つだけで、相手の側から逆向きに辿っても同じ組になり、
    /// 選んだ道のどの k-mer も間引く前のリードに C_元の深さの下限 回以上出るときだけ埋める。
    /// ほかの unitig の途中に着く道があるとき (反復や PCR のキメラ)、深さの近い別の道があるとき (株の混ざり)、同じ unitig の両端どうしは埋めない。
    /// 両端とも行き止まりの短い小片 (谷の途中で所々だけカットオフを越えた k-mer) は通ってよい。
    /// プライマーの所に変異があるアンプリコンは増えにくく、浅いうえに、隣のアンプリコンの端の塩基がプライマーの塩基のまま残って道が相手の頭に着かない。
    /// タイル状のアンプリコンで、道が相手の頭からプライマーの長さ以内の 1 か所にだけ入るなら、そこより前の頭はプライマーの塩基とみて捨てて繋ぐ
    /// (その頭を読むリードの大半が、頭から内向きに読み始めているときだけ)。
    /// R1 と R2 の重なりが繋ぐ下限にわずかに足りない所では、挿入・欠失のあるリードだけが 1 本に繋がり、誤った道だけが途切れずに残る。
    /// そこで、選んだ道の写しで道より深い枝が途中で分かれていれば、その枝が行き止まりでも埋めない。
    /// タイル状のアンプリコンでは、浅いアンプリコンと隣との重なりが k-1 塩基に届かないと、控えの k-mer を辿っても相手に着かない。
    /// そのときは片側から辿れる所まで延ばし、延ばした端を GapJoiner の決まりで繋げるときだけ残す (繋げなければ元に戻す)。
    /// 控えがあるとき (多数側を通す書き方) だけ働く。
    /// </remarks>
    internal static class GapFiller
    {
        #region 定数

        /// <summary>
        /// 埋める長さの上限 (塩基)
        /// </summary>
        public const int C_長さの上限 = 1_000;

        /// <summary>
        /// 埋める道の k-mer が、どれも間引く前のリードに出る回数の下限
        /// </summary>
        public const double C_元の深さの下限 = 3D;

        /// <summary>
        /// 別の道の深さが、選んだ道の同じ区間の最小の深さのこの比を超えたら埋めない
        /// </summary>
        public const double C_別の道の比 = 0.5D;

        /// <summary>
        /// 相手の頭をプライマーの塩基とみて捨てるのに要る、頭の k-mer を頭から内向きに読むリードの割合の下限
        /// </summary>
        public const double C_頭を内向きに読む割合 = 0.5D;

        /// <summary>
        /// 1 つの行き止まりから辿る k-mer の数の上限 (超えたら反復や宿主の浅い配列とみて諦める)
        /// </summary>
        public const int C_辿る数の上限 = 5_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 行き止まりの間を埋める道を探す (索引は変えない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (カットオフ未満の k-mer を控えていること)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_Isアンプリコン">タイル状のアンプリコンか (真なら、相手の端のプライマーの塩基を捨てて繋ぐことがある)</param>
        /// <returns>埋める道 (行き止まりの最後の k-mer から、相手の最初の (頭を捨てるならその次の) k-mer まで) と、道の k-mer の最小の深さ、捨てる相手の頭の k-mer</returns>
        public static List<(string A_道, double A_最小の深さ, IReadOnlyList<string> A_捨てる頭)> Get_埋める道(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, bool p_Isアンプリコン = false)
        {
            if (p_索引.A_控えkmer数 == 0)
            {
                return [];
            }

            var l_表 = Get_端の表(p_unitig群, p_索引);
            var l_歩き群 = new 歩き?[l_表.A_行き止まり群.Count];
            _ = Parallel.For(0, l_歩き群.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_番 =>
            {
                l_歩き群[l_番] = Get_歩き(l_表.A_行き止まり群[l_番].A_kmer, l_表.A_行き止まり群[l_番].A_番号, l_表, p_索引, p_Isアンプリコン, []);
            });

            // 相手の側から (逆相補の行き止まりとして) 辿っても同じ組になるものだけ。同じ組は両方の向きで見つかるので、片方だけ使う
            Dictionary<string, string> l_着いた先 = new(StringComparer.Ordinal);
            foreach (var l_歩き in l_歩き群)
            {
                if (l_歩き is { A_捨てる頭.Count: 0 })
                {
                    l_着いた先[l_歩き.A_始め] = l_歩き.A_終わり;
                }
            }

            var l_組 = l_歩き群.OfType<歩き>()
                .Where(x => x.A_捨てる頭.Count > 0 ? Is戻っても同じ(x) : l_着いた先.TryGetValue(Util.V_逆相補(x.A_終わり), out var l_戻り) && l_戻り == Util.V_逆相補(x.A_始め) && string.CompareOrdinal(x.A_始め, Util.V_逆相補(x.A_終わり)) <= 0)
                .OrderBy(static x => x.A_始め, StringComparer.Ordinal)
                .ToList();
            if (l_組.Count == 0)
            {
                return [];
            }

            // どの組の k-mer も、元のリードを 1 回だけ読んで数える
            var l_kmer群 = l_組.SelectMany(x => x.A_次群.Keys.Append(x.A_終わり).Concat(x.A_次群.Keys.SelectMany(y => Get_控えの隣(y, p_索引))).Concat(Get_控えの隣(x.A_終わり, p_索引)).Concat(x.A_捨てる頭)).Distinct(StringComparer.Ordinal).ToList();
            var l_鎖ごとの深さ = l_kmer群.Zip(p_深さ計.Get_深さ群(l_kmer群)).ToDictionary(static x => x.First, static x => x.Second, StringComparer.Ordinal);
            var l_深さ = l_鎖ごとの深さ.ToDictionary(static x => x.Key, static x => x.Value.A_合計, StringComparer.Ordinal);
            List<(string, double, IReadOnlyList<string>)> l_結果 = [];
            HashSet<string> l_使った = new(StringComparer.Ordinal);
            foreach (var l_歩き in l_組)
            {
                // プライマーで始まるリードは、頭から内向きに読む。外向きに読み終わるリードが多ければ、頭は試料の塩基なので捨てない
                if (l_歩き.A_捨てる頭.Count > 0
                    && l_鎖ごとの深さ[l_歩き.A_捨てる頭[0]] is var l_頭の深さ
                    && (l_頭の深さ.A_順鎖 ?? 0D) < Math.Max(C_元の深さの下限, C_頭を内向きに読む割合 * l_頭の深さ.A_合計))
                {
                    continue;
                }

                var l_道 = Get_深い道(l_歩き, l_深さ);
                var l_間 = l_道.Skip(1).SkipLast(1).ToList();
                if (l_間.Count == 0 || l_間.Any(x => l_深さ[x] < C_元の深さの下限) || Has深い写しの枝(l_道, l_深さ, p_索引) || Has近い深さの別の道(l_歩き, l_道, l_深さ) || Has余分な隣(l_道, p_索引, [.. l_歩き.A_捨てる頭.Select(UnitigBuilder.Get_正規向き)]))
                {
                    continue;
                }

                var l_正規群 = l_間.Select(UnitigBuilder.Get_正規向き).ToList();
                if (l_正規群.Distinct(StringComparer.Ordinal).Count() != l_正規群.Count || l_正規群.Any(l_使った.Contains))
                {
                    continue;
                }

                l_使った.UnionWith(l_正規群);
                l_結果.Add((l_道[0] + string.Concat(l_道.Skip(1).Select(static x => x[^1])), l_間.Min(x => l_深さ[x]), l_歩き.A_捨てる頭));
            }

            return l_結果;

            // 頭を捨てる相手は行き止まりの表に無い k-mer に着くので、そこから逆向きに辿り直して確かめる
            bool Is戻っても同じ(歩き p_歩き)
            {
                return Get_歩き(Util.V_逆相補(p_歩き.A_終わり), p_歩き.A_相手, l_表, p_索引, false, [.. p_歩き.A_捨てる頭.Select(UnitigBuilder.Get_正規向き)]) is { } l_戻り && l_戻り.A_終わり == Util.V_逆相補(p_歩き.A_始め);
            }
        }

        /// <summary>
        /// 埋める道の k-mer を、信頼できる k-mer 集合に足す
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合 (足した k-mer はここに入る)</param>
        /// <param name="p_道群">Get_埋める道 の結果</param>
        public static void V_埋める(TrustedKmerIndex p_索引, IReadOnlyList<(string A_道, double A_最小の深さ, IReadOnlyList<string> A_捨てる頭)> p_道群)
        {
            var l_k長 = p_索引.A_k長;
            foreach (var (l_道, l_最小の深さ, l_捨てる頭) in p_道群)
            {
                foreach (var l_kmer in l_捨てる頭)
                {
                    p_索引.V_除去(Util.V_変換_塩基列(l_kmer));
                }

                for (var l_位置 = 1; l_位置 + l_k長 < l_道.Length; l_位置++)
                {
                    var l_kmer = Util.V_変換_塩基列(l_道.Substring(l_位置, l_k長));
                    if (!p_索引.Haskmer(l_kmer))
                    {
                        _ = p_索引.Is成功_追加_信頼kmer(l_kmer, p_索引.Get_控えカバレッジ(l_kmer));
                    }
                }

                Logger.V_出力(メッセージID.深さの隙間を埋めた, Math.Max(0, l_道.Length - (2 * l_k長)), l_最小の深さ);
            }
        }

        /// <summary>
        /// 行き止まりを控えの k-mer で延ばし、延ばした端が k-1 塩基より短い重なりで相手に繋がるときだけ残す (タイル状のアンプリコンの継ぎ目)
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (埋める道で埋めた後のもの)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (繋げた分だけ k-mer が増える)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <returns>繋がった延び (行き止まりの最後の k-mer から延ばした端まで) と、延びの k-mer の最小の深さ</returns>
        public static List<(string A_道, double A_最小の深さ)> V_延ばして繋ぐ(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計)
        {
            if (p_索引.A_控えkmer数 == 0)
            {
                return [];
            }

            var l_k長 = p_索引.A_k長;
            var l_行き止まり群 = Get_端の表(p_unitig群, p_索引).A_行き止まり群;
            var l_延び先群 = new Dictionary<string, List<string>>?[l_行き止まり群.Count];
            _ = Parallel.For(0, l_延び先群.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_番 =>
            {
                l_延び先群[l_番] = Get_延び先(l_行き止まり群[l_番].A_kmer, p_索引);
            });

            var l_kmer群 = l_延び先群.Where(static x => x is not null).SelectMany(static x => x!.Keys).Distinct(StringComparer.Ordinal).ToList();
            var l_深さ = l_kmer群.Zip(p_深さ計.Get_深さ群(l_kmer群)).ToDictionary(static x => x.First, static x => x.Second.A_合計, StringComparer.Ordinal);
            List<(List<string> A_道, List<string> A_正規群)> l_延び群 = [];
            HashSet<string> l_使った = new(StringComparer.Ordinal);
            for (var l_番 = 0; l_番 < l_延び先群.Length; l_番++)
            {
                if (l_延び先群[l_番] is not { } l_次群)
                {
                    continue;
                }

                var l_道 = Get_深い延び(l_行き止まり群[l_番].A_kmer, l_次群, l_深さ);
                var l_正規群 = l_道.Skip(1).Select(UnitigBuilder.Get_正規向き).ToList();
                if (l_正規群.Count == 0 || l_正規群.Any(l_使った.Contains) || Has余分な隣(l_道, p_索引, []))
                {
                    continue;
                }

                l_使った.UnionWith(l_正規群);
                l_延び群.Add((l_道, l_正規群));
            }

            if (l_延び群.Count == 0)
            {
                return [];
            }

            foreach (var l_kmer in l_延び群.SelectMany(static x => x.A_正規群))
            {
                var l_塩基列 = Util.V_変換_塩基列(l_kmer);
                _ = p_索引.Is成功_追加_信頼kmer(l_塩基列, p_索引.Get_控えカバレッジ(l_塩基列));
            }

            HashSet<string> l_繋がった端 = new(StringComparer.Ordinal);
            var l_延びた端 = l_延び群.Select(static x => x.A_道[^1]).ToHashSet(StringComparer.Ordinal);
            foreach (var l_継ぎ目 in GapJoiner.Get_継ぎ目(UnitigBuilder.Get_unitig群(p_索引), p_索引))
            {
                string[] l_両端 = [l_継ぎ目.A_行き止まり[^l_k長..], Util.V_逆相補(l_継ぎ目.A_始まり[..l_k長]),];
                if (l_両端.Any(l_延びた端.Contains) && GapJoiner.V_繋ぐ(p_索引, [l_継ぎ目]) > 0)
                {
                    l_繋がった端.UnionWith(l_両端);
                }
            }

            List<(string, double)> l_結果 = [];
            foreach (var (l_道, l_正規群) in l_延び群)
            {
                if (l_繋がった端.Contains(l_道[^1]))
                {
                    var l_最小の深さ = l_道.Skip(1).Min(x => l_深さ[x]);
                    l_結果.Add((l_道[0] + string.Concat(l_道.Skip(1).Select(static x => x[^1])), l_最小の深さ));
                    Logger.V_出力(メッセージID.深さの隙間を埋めた, l_正規群.Count, l_最小の深さ);
                    continue;
                }

                foreach (var l_kmer in l_正規群)
                {
                    p_索引.V_除去(Util.V_変換_塩基列(l_kmer));
                }
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 行き止まりから控えの k-mer だけで届く所を集める
        /// </summary>
        /// <param name="p_始め">行き止まりの最後の k-mer</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>k-mer → 次の k-mer (信頼できる k-mer に着くか、辿る数が多すぎるなら null)</returns>
        private static Dictionary<string, List<string>>? Get_延び先(string p_始め, TrustedKmerIndex p_索引)
        {
            Dictionary<string, List<string>> l_次群 = new(StringComparer.Ordinal) { [p_始め] = [] };
            var l_待ち = new Queue<string>([p_始め]);
            while (l_待ち.TryDequeue(out var l_kmer))
            {
                foreach (var l_塩基 in Consts.塩基文字)
                {
                    var l_次 = l_kmer[1..] + l_塩基;
                    var l_塩基列 = Util.V_変換_塩基列(l_次);
                    if (p_索引.Haskmer(l_塩基列))
                    {
                        return null;
                    }

                    if (p_索引.Get_控えカバレッジ(l_塩基列) < MinorPathRescuer.C_控えの下限)
                    {
                        continue;
                    }

                    l_次群[l_kmer].Add(l_次);
                    if (l_次群.TryAdd(l_次, []))
                    {
                        l_待ち.Enqueue(l_次);
                    }
                }

                if (l_次群.Count > C_辿る数の上限)
                {
                    return null;
                }
            }

            return l_次群;
        }

        /// <summary>
        /// 行き止まりから、いちばん深い k-mer を選びながら延ばす (深さが下限に届かない、深さの近い別の道がある、上限の長さに届く、前へ戻る所で止める)
        /// </summary>
        /// <param name="p_始め">行き止まりの最後の k-mer</param>
        /// <param name="p_次群">k-mer → 次の k-mer</param>
        /// <param name="p_深さ">k-mer ごとの元のリードでの深さ</param>
        /// <returns>延びの k-mer (始めを含む)</returns>
        private static List<string> Get_深い延び(string p_始め, Dictionary<string, List<string>> p_次群, Dictionary<string, double> p_深さ)
        {
            List<string> l_道 = [p_始め];
            HashSet<string> l_通った = new(StringComparer.Ordinal) { UnitigBuilder.Get_正規向き(p_始め) };
            while (l_道.Count <= C_長さの上限)
            {
                var l_候補 = p_次群[l_道[^1]].OrderByDescending(x => p_深さ[x]).ThenBy(static x => x, StringComparer.Ordinal).ToList();
                if (l_候補.Count == 0
                    || p_深さ[l_候補[0]] < C_元の深さの下限
                    || (l_候補.Count > 1 && p_深さ[l_候補[1]] > C_別の道の比 * p_深さ[l_候補[0]])
                    || !l_通った.Add(UnitigBuilder.Get_正規向き(l_候補[0])))
                {
                    break;
                }

                l_道.Add(l_候補[0]);
            }

            return l_道;
        }

        /// <summary>
        /// 行き止まり、相手の始まり、通ってよい小片を集める
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>端の表</returns>
        private static 端の表 Get_端の表(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_表 = new 端の表([], new(StringComparer.Ordinal), new(StringComparer.Ordinal), new(StringComparer.Ordinal));
            for (var l_番号 = 0; l_番号 < p_unitig群.Count; l_番号++)
            {
                var l_配列 = p_unitig群[l_番号];
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                var l_Is末尾が行き止まり = p_索引.Get_出次数(l_塩基列.AsSpan(l_塩基列.Length - l_k長)) == 0;
                var l_Is先頭が始まり = p_索引.Get_入次数(l_塩基列.AsSpan(0, l_k長)) == 0;
                if (l_配列.Length < 2 * l_k長)
                {
                    if (l_Is末尾が行き止まり && l_Is先頭が始まり)
                    {
                        l_表.A_小片のkmer.UnionWith(MinorPathRescuer.Get_kmer群(l_配列, l_k長));
                    }

                    continue;
                }

                foreach (var (l_向き, l_Is行き, l_Is始め) in new[] { (l_配列, l_Is末尾が行き止まり, l_Is先頭が始まり), (Util.V_逆相補(l_配列), l_Is先頭が始まり, l_Is末尾が行き止まり), })
                {
                    if (l_Is行き)
                    {
                        l_表.A_行き止まり群.Add((l_向き[^l_k長..], l_番号));
                    }

                    if (l_Is始め)
                    {
                        l_表.A_始まり[l_向き[..l_k長]] = l_番号;
                        for (var l_位置 = 1; l_位置 <= Math.Min(2 * l_k長, l_向き.Length - l_k長); l_位置++)
                        {
                            l_表.A_始まりの近く[l_向き.Substring(l_位置, l_k長)] = (l_番号, l_向き[..(l_位置 + l_k長)]);
                        }
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 1 つの行き止まりから控えの k-mer を辿り、着く相手が 1 つだけなら、その相手へ着く道の k-mer だけを残して返す
        /// </summary>
        /// <param name="p_始め">行き止まりの最後の k-mer</param>
        /// <param name="p_番号">行き止まりの unitig の番号</param>
        /// <param name="p_表">端の表</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <param name="p_Is頭を捨てる">相手の頭のプライマーの塩基を捨てて、その次の k-mer に着いてよいか</param>
        /// <param name="p_無いとみるkmer">捨てる頭の k-mer (正規向き)。無いものとして辿る</param>
        /// <returns>辿った道 (相手がない・2 つ以上・別の unitig の途中に着く・辿る数が多すぎるなら null)</returns>
        private static 歩き? Get_歩き(string p_始め, int p_番号, 端の表 p_表, TrustedKmerIndex p_索引, bool p_Is頭を捨てる, HashSet<string> p_無いとみるkmer)
        {
            Dictionary<string, List<string>> l_次群 = new(StringComparer.Ordinal);
            HashSet<int> l_途中に着いた = [];
            List<(string A_前, string A_kmer)> l_近くへ = [];
            IReadOnlyList<string> l_捨てる頭 = [];
            string? l_終わり = null;
            List<string> l_今 = [p_始め];
            l_次群[p_始め] = [];
            for (var l_歩数 = 1; l_歩数 <= C_長さの上限 + p_索引.A_k長 && l_今.Count > 0; l_歩数++)
            {
                List<string> l_次の層 = [];
                foreach (var l_kmer in l_今)
                {
                    foreach (var l_塩基 in Consts.塩基文字)
                    {
                        var l_次 = l_kmer[1..] + l_塩基;
                        var l_塩基列 = Util.V_変換_塩基列(l_次);
                        if (p_索引.Haskmer(l_塩基列))
                        {
                            if (p_無いとみるkmer.Contains(UnitigBuilder.Get_正規向き(l_次)))
                            {
                                continue;
                            }

                            if (p_表.A_始まり.TryGetValue(l_次, out var l_相手))
                            {
                                if (l_相手 == p_番号 || (l_終わり is not null && l_終わり != l_次))
                                {
                                    return null;
                                }

                                l_終わり = l_次;
                                l_次群[l_kmer].Add(l_次);
                                continue;
                            }

                            if (!p_表.A_小片のkmer.Contains(UnitigBuilder.Get_正規向き(l_次)))
                            {
                                // 相手の頭の近くに戻る道は、端の近くの違いなので後で相手と突き合わせる。ほかの所の途中なら諦める
                                if (!p_表.A_始まりの近く.TryGetValue(l_次, out var l_近い))
                                {
                                    return null;
                                }

                                _ = l_途中に着いた.Add(l_近い.A_番号);
                                l_近くへ.Add((l_kmer, l_次));
                                continue;
                            }
                        }
                        else if (p_索引.Get_控えカバレッジ(l_塩基列) < MinorPathRescuer.C_控えの下限)
                        {
                            continue;
                        }

                        l_次群[l_kmer].Add(l_次);
                        if (l_次群.TryAdd(l_次, []))
                        {
                            l_次の層.Add(l_次);
                        }
                    }

                    if (l_次群.Count > C_辿る数の上限)
                    {
                        return null;
                    }
                }

                l_今 = l_次の層;
            }

            // 相手の頭には着かず、頭からプライマーの長さ以内の 1 か所にだけ入るなら、その前の頭はプライマーの塩基とみて捨てる
            if (p_Is頭を捨てる && l_終わり is null && l_近くへ.Count == 1)
            {
                var (l_入る前, l_入る所) = l_近くへ[0];
                var l_頭から = p_表.A_始まりの近く[l_入る所].A_頭から;
                if (p_表.A_始まりの近く[l_入る所].A_番号 != p_番号 && l_頭から.Length - p_索引.A_k長 <= TipClipper.C_プライマーの長さ)
                {
                    l_終わり = l_入る所;
                    l_次群[l_入る前].Add(l_入る所);
                    l_捨てる頭 = [.. Enumerable.Range(0, l_頭から.Length - p_索引.A_k長).Select(x => l_頭から.Substring(x, p_索引.A_k長))];
                }
            }

            if (l_終わり is null || l_途中に着いた.Any(x => x != Get_相手の番号(l_終わり)))
            {
                return null;
            }

            // 相手へ着かない枝 (読み誤りの行き止まり) を除く
            Dictionary<string, List<string>> l_前群 = new(StringComparer.Ordinal);
            foreach (var (l_kmer, l_先群) in l_次群)
            {
                foreach (var l_先 in l_先群)
                {
                    if (!l_前群.TryGetValue(l_先, out var l_群))
                    {
                        l_群 = [];
                        l_前群[l_先] = l_群;
                    }

                    l_群.Add(l_kmer);
                }
            }

            HashSet<string> l_着く = new(StringComparer.Ordinal) { l_終わり };
            var l_待ち = new Queue<string>(l_着く);
            while (l_待ち.TryDequeue(out var l_kmer))
            {
                foreach (var l_前 in l_前群.GetValueOrDefault(l_kmer, []))
                {
                    if (l_着く.Add(l_前))
                    {
                        l_待ち.Enqueue(l_前);
                    }
                }
            }

            return new 歩き(p_始め, l_終わり, Get_相手の番号(l_終わり), l_捨てる頭, l_次群.Where(x => l_着く.Contains(x.Key)).ToDictionary(static x => x.Key, x => x.Value.Where(l_着く.Contains).ToList(), StringComparer.Ordinal));

            int Get_相手の番号(string p_kmer)
            {
                return p_表.A_始まり.TryGetValue(p_kmer, out var l_番) ? l_番 : p_表.A_始まりの近く[p_kmer].A_番号;
            }
        }

        /// <summary>
        /// 始めから終わりまでの道のうち、k-mer の深さの逆数の和が最も小さいもの
        /// </summary>
        /// <param name="p_歩き">辿った道</param>
        /// <param name="p_深さ">k-mer ごとの元のリードでの深さ</param>
        /// <returns>道の k-mer (始めと終わりを含む)</returns>
        private static List<string> Get_深い道(歩き p_歩き, IReadOnlyDictionary<string, double> p_深さ)
        {
            Dictionary<string, string> l_前 = new(StringComparer.Ordinal);
            Dictionary<string, double> l_和 = new(StringComparer.Ordinal) { [p_歩き.A_始め] = 0D };
            HashSet<string> l_済み = new(StringComparer.Ordinal);
            var l_待ち = new PriorityQueue<string, (double, string)>();
            l_待ち.Enqueue(p_歩き.A_始め, (0D, p_歩き.A_始め));
            while (l_待ち.TryDequeue(out var l_kmer, out _))
            {
                if (l_kmer == p_歩き.A_終わり)
                {
                    break;
                }

                if (!l_済み.Add(l_kmer))
                {
                    continue;
                }

                foreach (var l_次 in p_歩き.A_次群[l_kmer])
                {
                    var l_足した和 = l_和[l_kmer] + (1D / Math.Max(0.5D, p_深さ[l_次]));
                    if (!l_和.TryGetValue(l_次, out var l_今の和) || l_足した和 < l_今の和)
                    {
                        l_和[l_次] = l_足した和;
                        l_前[l_次] = l_kmer;
                        l_待ち.Enqueue(l_次, (l_足した和, l_次));
                    }
                }
            }

            List<string> l_道 = [p_歩き.A_終わり];
            while (l_道[^1] != p_歩き.A_始め)
            {
                l_道.Add(l_前[l_道[^1]]);
            }

            l_道.Reverse();
            return l_道;
        }

        /// <summary>
        /// k-mer の前後に隣り合う、控えの k-mer
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>控えの k-mer (前に隣り合うもの、後に隣り合うもの)</returns>
        private static IEnumerable<string> Get_控えの隣(string p_kmer, TrustedKmerIndex p_索引)
        {
            return Get_控えの次(p_kmer, p_索引).Concat(Get_控えの次(Util.V_逆相補(p_kmer), p_索引).Select(Util.V_逆相補));
        }

        /// <summary>
        /// k-mer の後に隣り合う、控えの k-mer
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>控えの k-mer (塩基の順)</returns>
        private static IEnumerable<string> Get_控えの次(string p_kmer, TrustedKmerIndex p_索引)
        {
            return Consts.塩基文字.Select(x => p_kmer[1..] + x).Where(x => p_索引.Get_控えカバレッジ(Util.V_変換_塩基列(x)) >= MinorPathRescuer.C_控えの下限);
        }

        /// <summary>
        /// 選んだ道の写しで、選んだ道より深い枝が、途中で分かれているか (相手に着かない枝も見る)
        /// </summary>
        /// <remarks>
        /// 同じ所を少し違う塩基で読むリードのほうが多いなら、選んだ道の塩基は誤りかもしれない。道と似ていない枝 (離れた所へ飛ぶ PCR のキメラなど) は数えない。
        /// </remarks>
        /// <param name="p_道">選んだ道</param>
        /// <param name="p_深さ">k-mer ごとの元のリードでの深さ</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>あれば真</returns>
        private static bool Has深い写しの枝(List<string> p_道, IReadOnlyDictionary<string, double> p_深さ, TrustedKmerIndex p_索引)
        {
            // 前へ合わさる枝は、逆相補の道から分かれる枝として見る
            return Has深い写しの枝_片側(p_道, x => p_深さ[x], p_索引)
                || Has深い写しの枝_片側([.. p_道.AsEnumerable().Reverse().Select(Util.V_逆相補)], x => p_深さ[Util.V_逆相補(x)], p_索引);
        }

        /// <summary>
        /// 選んだ道の写しで、選んだ道より深い枝が、道の向きに分かれているか
        /// </summary>
        /// <param name="p_道">選んだ道 (の 1 つの向き)</param>
        /// <param name="p_深さ">k-mer の元のリードでの深さ</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>あれば真</returns>
        private static bool Has深い写しの枝_片側(List<string> p_道, Func<string, double> p_深さ, TrustedKmerIndex p_索引)
        {
            for (var l_番 = 0; l_番 < p_道.Count - 1; l_番++)
            {
                foreach (var l_枝 in Get_控えの次(p_道[l_番], p_索引).Where(x => x != p_道[l_番 + 1] && p_深さ(x) > p_深さ(p_道[l_番 + 1])))
                {
                    // 分かれた後の塩基を、控えに最も多く出る k-mer に沿って道の終わりまで延ばし、道の塩基と並べる
                    var l_道の塩基 = string.Concat(p_道.Skip(l_番 + 1).Select(static x => x[^1]));
                    var l_枝の塩基 = new StringBuilder().Append(l_枝[^1]);
                    HashSet<string> l_通った = new(StringComparer.Ordinal) { l_枝 };
                    var l_今 = l_枝;
                    while (l_枝の塩基.Length < l_道の塩基.Length && Get_控えの次(l_今, p_索引).MaxBy(x => p_索引.Get_控えカバレッジ(Util.V_変換_塩基列(x))) is { } l_次 && l_通った.Add(l_次))
                    {
                        _ = l_枝の塩基.Append(l_次[^1]);
                        l_今 = l_次;
                    }

                    if (MinorFragmentTrimmer.Get_写しの所(l_枝の塩基.ToString(), l_道の塩基, p_Is頭も自由: false) is not null)
                    {
                        return true;
                    }
                }
            }

            return false;
        }

        /// <summary>
        /// 選んだ道から分かれて戻る別の道に、同じ区間の選んだ道と深さの近いものがあるか
        /// </summary>
        /// <param name="p_歩き">辿った道</param>
        /// <param name="p_道">選んだ道</param>
        /// <param name="p_深さ">k-mer ごとの元のリードでの深さ</param>
        /// <returns>近い深さの別の道か、前へ戻る道 (反復) があれば真</returns>
        private static bool Has近い深さの別の道(歩き p_歩き, List<string> p_道, IReadOnlyDictionary<string, double> p_深さ)
        {
            var l_位置 = p_道.Select(static (x, i) => (x, i)).ToDictionary(static x => x.x, static x => x.i, StringComparer.Ordinal);
            for (var l_入口 = 0; l_入口 < p_道.Count - 1; l_入口++)
            {
                // 入口から道の外へ出て、最も浅い k-mer がなるべく深くなるように辿り、道へ戻った所で比べる
                Dictionary<string, double> l_幅 = new(StringComparer.Ordinal);
                var l_待ち = new PriorityQueue<string, double>();
                foreach (var l_次 in p_歩き.A_次群[p_道[l_入口]].Where(x => x != p_道[l_入口 + 1]))
                {
                    if (l_位置.ContainsKey(l_次))
                    {
                        return true;
                    }

                    l_幅[l_次] = p_深さ[l_次];
                    l_待ち.Enqueue(l_次, -p_深さ[l_次]);
                }

                HashSet<string> l_済み = new(StringComparer.Ordinal);
                while (l_待ち.TryDequeue(out var l_kmer, out _))
                {
                    if (!l_済み.Add(l_kmer))
                    {
                        continue;
                    }

                    foreach (var l_次 in p_歩き.A_次群[l_kmer])
                    {
                        if (l_位置.TryGetValue(l_次, out var l_出口))
                        {
                            if (l_出口 <= l_入口 + 1 || l_幅[l_kmer] > C_別の道の比 * p_道.Skip(l_入口 + 1).Take(l_出口 - l_入口 - 1).Min(x => p_深さ[x]))
                            {
                                return true;
                            }

                            continue;
                        }

                        var l_次の幅 = Math.Min(l_幅[l_kmer], p_深さ[l_次]);
                        if (!l_幅.TryGetValue(l_次, out var l_今の幅) || l_次の幅 > l_今の幅)
                        {
                            l_幅[l_次] = l_次の幅;
                            l_待ち.Enqueue(l_次, -l_次の幅);
                        }
                    }
                }
            }

            return false;
        }

        /// <summary>
        /// 道の k-mer を足すと、道のほかの信頼できる k-mer と隣り合って新しい分かれ道ができるか
        /// </summary>
        /// <param name="p_道">選んだ道</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_捨てる頭">捨てる相手の頭の k-mer (正規向き。隣とみない)</param>
        /// <returns>できるなら真</returns>
        private static bool Has余分な隣(List<string> p_道, TrustedKmerIndex p_索引, IReadOnlyList<string> p_捨てる頭)
        {
            var l_道の中 = p_道.Select(UnitigBuilder.Get_正規向き).ToHashSet(StringComparer.Ordinal);
            for (var l_番 = 0; l_番 < p_道.Count; l_番++)
            {
                foreach (var l_塩基 in Consts.塩基文字)
                {
                    // 始めの前と終わりの後は、もとの unitig の中なので見ない
                    var l_後 = l_番 < p_道.Count - 1 ? p_道[l_番][1..] + l_塩基 : null;
                    var l_前 = l_番 > 0 ? l_塩基 + p_道[l_番][..^1] : null;
                    if ((l_後 is not null && l_後 != p_道[l_番 + 1] && Is足すと隣(l_後)) || (l_前 is not null && l_前 != p_道[l_番 - 1] && Is足すと隣(l_前)))
                    {
                        return true;
                    }
                }
            }

            return false;

            bool Is足すと隣(string p_kmer)
            {
                var l_正規 = UnitigBuilder.Get_正規向き(p_kmer);
                return l_道の中.Contains(l_正規) || (p_索引.Haskmer(Util.V_変換_塩基列(p_kmer)) && !p_捨てる頭.Contains(l_正規));
            }
        }

        #endregion

        #region 内部型

        /// <summary>
        /// 行き止まりから辿るときに引く表
        /// </summary>
        /// <param name="A_行き止まり群">行き止まりの最後の k-mer と unitig の番号</param>
        /// <param name="A_始まり">入口のない端の最初の k-mer → unitig の番号</param>
        /// <param name="A_始まりの近く">入口のない端から 2k 塩基以内の k-mer → unitig の番号と、端からその k-mer の終わりまでの配列</param>
        /// <param name="A_小片のkmer">両端とも行き止まりの短い小片の k-mer (正規向き)</param>
        private sealed record 端の表(List<(string A_kmer, int A_番号)> A_行き止まり群, Dictionary<string, int> A_始まり, Dictionary<string, (int A_番号, string A_頭から)> A_始まりの近く, HashSet<string> A_小片のkmer);

        /// <summary>
        /// 1 つの行き止まりから相手まで辿った k-mer の繋がり
        /// </summary>
        /// <param name="A_始め">行き止まりの最後の k-mer</param>
        /// <param name="A_終わり">相手の最初の k-mer (頭を捨てるなら、捨てた後の最初の k-mer)</param>
        /// <param name="A_相手">相手の unitig の番号</param>
        /// <param name="A_捨てる頭">捨てる相手の頭の k-mer (頭から内向きの向き。捨てないなら空)</param>
        /// <param name="A_次群">k-mer → 次の k-mer (相手へ着くものだけ。相手の k-mer は鍵に無い)</param>
        private sealed record 歩き(string A_始め, string A_終わり, int A_相手, IReadOnlyList<string> A_捨てる頭, Dictionary<string, List<string>> A_次群);

        #endregion
    }
}
