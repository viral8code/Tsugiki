using Tsugiki.Commons;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 行き止まりの端どうしが k-1 塩基より短く重なって途切れた継ぎ目を、重なりの配列で繋ぐ
    /// </summary>
    /// <remarks>
    /// タイル状のアンプリコンでは、隣り合うアンプリコンのリードが重なるのは継ぎ目の数十塩基だけで、重なりが k-1 塩基に届かないと
    /// 継ぎ目をまたぐ k-mer がどのリードにもなく、ゲノムがアンプリコンごとに切れる (k を小さくすれば繋がるが、反復の多いゲノムでは切れやすくなる)。
    /// そこで、出口のない端 (行き止まり) と入口のない端 (始まり) の組で、行き止まりの末尾と始まりの先頭が C_重なりの下限 塩基以上 k-1 塩基未満で
    /// 完全に一致するものを探す。いちばん長く重なる相手が 1 つだけで、ほかに重なる相手はどれもそれと繋いだ並びに乗り (継ぎ目の間に残った数個の k-mer の小片など)、
    /// 相手の側から選んでも同じ組になり、重なりの配列が関わる配列のほかに出ないときだけ、継ぎ目をまたぐ k-mer を索引に足して繋ぐ。小さい k (重なりの下限 + 1) で組んだのと同じ繋がりを、行き止まりの所でだけ使うことになる。
    /// 同じ配列の両端どうし (環に閉じる) と、配列とその逆相補 (折り返し) は繋がない (短い末端反復を持つ線状のゲノムを環にしないため)。
    /// 短い枝 (2k 塩基未満で片側が分岐に付いたもの) は読み誤りの枝のこともあるので繋がない。
    /// </remarks>
    internal static class GapJoiner
    {
        #region 定数

        /// <summary>
        /// 繋ぐのに要る、行き止まりと始まりの重なりの塩基数の下限
        /// </summary>
        public const int C_重なりの下限 = 30;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 繋げる継ぎ目を探す (索引は変えない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>繋ぐ継ぎ目 (行き止まりの向きの配列、始まりの向きの配列、重なりの塩基数)</returns>
        public static List<(string A_行き止まり, string A_始まり, int A_重なり)> Get_継ぎ目(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            if (l_k長 - 2 < C_重なりの下限)
            {
                return [];
            }

            // 行き止まり (末尾の k-mer に出口がない向き) と始まり (先頭の k-mer に入口がない向き) を、どの unitig かと一緒に集める。
            // 2k 塩基未満のものは、両端とも行き止まりの小片 (継ぎ目の間に残った数個の k-mer) だけ使う (片側が分岐に付いた短い枝は読み誤りのことがある)
            List<(string A_配列, int A_番号)> l_行き止まり群 = [];
            Dictionary<string, List<(string A_配列, int A_番号)>> l_始まりの頭 = new(StringComparer.Ordinal);
            for (var l_番号 = 0; l_番号 < p_unitig群.Count; l_番号++)
            {
                var l_配列 = p_unitig群[l_番号];
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                var l_Is末尾が行き止まり = p_索引.Get_出次数(l_塩基列.AsSpan(l_塩基列.Length - l_k長)) == 0;
                var l_Is先頭が始まり = p_索引.Get_入次数(l_塩基列.AsSpan(0, l_k長)) == 0;
                if (l_配列.Length < 2 * l_k長 && !(l_Is末尾が行き止まり && l_Is先頭が始まり))
                {
                    continue;
                }

                var l_逆 = Util.V_逆相補(l_配列);
                foreach (var (l_向き, l_Is行き, l_Is始め) in new[] { (l_配列, l_Is末尾が行き止まり, l_Is先頭が始まり), (l_逆, l_Is先頭が始まり, l_Is末尾が行き止まり) })
                {
                    if (l_Is行き)
                    {
                        l_行き止まり群.Add((l_向き, l_番号));
                    }

                    if (l_Is始め && l_向き.Length >= C_重なりの下限)
                    {
                        var l_頭 = l_向き[..C_重なりの下限];
                        if (!l_始まりの頭.TryGetValue(l_頭, out var l_群))
                        {
                            l_群 = [];
                            l_始まりの頭[l_頭] = l_群;
                        }

                        l_群.Add((l_向き, l_番号));
                    }
                }
            }

            // 行き止まりごとに相手を選ぶ: いちばん長く重なる始まりが 1 つだけで、ほかに重なる始まりはどれもそれと同じ並びに乗ること
            Dictionary<string, (string A_始まり, int A_始め番号, int A_重なり, HashSet<int> A_関わる番号)> l_選んだ = new(StringComparer.Ordinal);
            foreach (var (l_行き, l_行き番号) in l_行き止まり群)
            {
                List<(string A_始まり, int A_番号, int A_重なり)> l_相手群 = [];
                for (var l_重なり = C_重なりの下限; l_重なり <= Math.Min(l_k長 - 2, l_行き.Length); l_重なり++)
                {
                    var l_末尾 = l_行き[^l_重なり..];
                    if (!l_始まりの頭.TryGetValue(l_末尾[..C_重なりの下限], out var l_群))
                    {
                        continue;
                    }

                    foreach (var (l_始め, l_始め番号) in l_群)
                    {
                        if (l_始め番号 != l_行き番号 && l_始め.Length > l_重なり && l_始め.StartsWith(l_末尾, StringComparison.Ordinal))
                        {
                            l_相手群.Add((l_始め, l_始め番号, l_重なり));
                        }
                    }
                }

                if (l_相手群.Count == 0)
                {
                    continue;
                }

                var l_最長 = l_相手群.Max(static x => x.A_重なり);
                var l_最良群 = l_相手群.Where(x => x.A_重なり == l_最長).ToList();
                if (l_最良群.Count != 1)
                {
                    continue;
                }

                var l_最良 = l_最良群[0];
                var l_繋いだ配列 = l_行き + l_最良.A_始まり[l_最良.A_重なり..];
                var l_Is揃う = l_相手群.All(x =>
                {
                    var l_始め位置 = l_行き.Length - x.A_重なり;
                    var l_長さ = Math.Min(x.A_始まり.Length, l_繋いだ配列.Length - l_始め位置);
                    return string.CompareOrdinal(x.A_始まり, 0, l_繋いだ配列, l_始め位置, l_長さ) == 0;
                });
                if (l_Is揃う)
                {
                    l_選んだ[l_行き] = (l_最良.A_始まり, l_最良.A_番号, l_最長, [l_行き番号, .. l_相手群.Select(static x => x.A_番号)]);
                }
            }

            // 始まりの側から (逆相補の行き止まりとして) 選んでも同じ相手になる組だけ。重なりの配列 (下限の長さ) は、関わる配列のほかに出ないこと
            Dictionary<string, HashSet<int>> l_出る所 = new(StringComparer.Ordinal);
            foreach (var (_, (l_始め, _, _, _)) in l_選んだ)
            {
                l_出る所[UnitigBuilder.Get_正規向き(l_始め[..C_重なりの下限])] = [];
            }

            for (var l_番号 = 0; l_番号 < p_unitig群.Count; l_番号++)
            {
                var l_配列 = p_unitig群[l_番号];
                for (var l_位置 = 0; l_位置 + C_重なりの下限 <= l_配列.Length; l_位置++)
                {
                    if (l_出る所.TryGetValue(UnitigBuilder.Get_正規向き(l_配列.Substring(l_位置, C_重なりの下限)), out var l_番号群))
                    {
                        _ = l_番号群.Add(l_番号);
                    }
                }
            }

            List<(string A_行き止まり, string A_始まり, int A_重なり)> l_結果 = [];
            foreach (var (l_行き, (l_始め, _, l_重なり, l_関わる)) in l_選んだ.OrderBy(static x => x.Key, StringComparer.Ordinal))
            {
                if (!l_選んだ.TryGetValue(Util.V_逆相補(l_始め), out var l_逆の選択) || l_逆の選択.A_始まり != Util.V_逆相補(l_行き))
                {
                    continue;
                }

                var l_関わる全部 = new HashSet<int>(l_関わる);
                l_関わる全部.UnionWith(l_逆の選択.A_関わる番号);
                if (!l_出る所[UnitigBuilder.Get_正規向き(l_始め[..C_重なりの下限])].IsSubsetOf(l_関わる全部))
                {
                    continue;
                }

                // 同じ継ぎ目は逆相補の向きでも見つかるので、片方だけ返す
                if (string.CompareOrdinal(l_行き, Util.V_逆相補(l_始め)) <= 0)
                {
                    l_結果.Add((l_行き, l_始め, l_重なり));
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 継ぎ目をまたぐ k-mer を索引に足して繋ぐ
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合 (足した k-mer はここに入る)</param>
        /// <param name="p_継ぎ目群">Get_継ぎ目 の結果</param>
        /// <returns>繋いだ継ぎ目の数</returns>
        public static int V_繋ぐ(TrustedKmerIndex p_索引, IReadOnlyList<(string A_行き止まり, string A_始まり, int A_重なり)> p_継ぎ目群)
        {
            var l_k長 = p_索引.A_k長;
            var l_繋いだ数 = 0;
            foreach (var (l_行き, l_始め, l_重なり) in p_継ぎ目群)
            {
                var l_つなぎ = Util.V_変換_塩基列(l_行き[^(l_k長 - 1)..] + l_始め[l_重なり..(l_k長 - 1)]);
                var l_行きの末尾 = Util.V_変換_塩基列(l_行き[^l_k長..]);
                var l_始めの先頭 = Util.V_変換_塩基列(l_始め[..l_k長]);
                var l_深さ = Math.Min(p_索引.Get_カバレッジ(l_行きの末尾), p_索引.Get_カバレッジ(l_始めの先頭));

                // 足す k-mer がどれも索引にないこと (あれば別の繋がりがあるので触らない)
                var l_足すkmer群 = Enumerable.Range(0, l_つなぎ.Length - l_k長 + 1).Select(x => l_つなぎ.AsSpan(x, l_k長).ToArray()).ToList();
                if (l_足すkmer群.Any(x => p_索引.Haskmer(x)))
                {
                    continue;
                }

                foreach (var l_kmer in l_足すkmer群)
                {
                    _ = p_索引.Is成功_追加_信頼kmer(l_kmer, l_深さ);
                }

                l_繋いだ数++;
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 行き止まりの端どうしを {l_重なり} bp の重なりで繋いだ ({l_行き.Length} bp と {l_始め.Length} bp、深さ {l_深さ})"));
            }

            return l_繋いだ数;
        }

        #endregion
    }
}
