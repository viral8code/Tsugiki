using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 先が、組んだ配列の別の所の写しになっている行き止まりの枝を刈る
    /// </summary>
    /// <remarks>
    /// コロナウイルスのサブゲノム RNA は、ゲノムの端のリーダー配列から各遺伝子の手前へ飛ぶ。PCR のキメラも、離れた 2 か所を継ぐ。
    /// どちらも本道に付いた短い行き止まりの枝になり、本道をそこで切る。深いことがあるので、深さだけでは読み誤りの枝のように刈れない。
    /// 枝の先が組んだ配列の別の所の写しなら、枝を外しても失う配列はないので、本道より浅ければ刈る。
    /// 続きがカットオフに届かずに切れた本物の道は、次の配列の頭とだけ重なる。写しの所の分岐点側に続きがあることを求めて、これを残す。
    /// タイル状のアンプリコンでは、プライマーが別の場所に付いた産物も、先頭のプライマーの塩基だけが本道と違う行き止まりの枝になる。
    /// 産物が多ければ本道より深いので、分岐点から先がプライマーの長さ以下の枝は、深さと写しの有無を問わず刈る。
    /// 本道のすぐ近くへ飛ぶ枝は、長さの違う本物の少数派かもしれないので、多数側を通す泡と同じ割合までだけ刈る。
    /// </remarks>
    internal static class JunctionTipTrimmer
    {
        #region 定数

        /// <summary>
        /// 刈る枝の長さと、写しを探す unitig の長さの境 (k 長の倍数)
        /// </summary>
        public const int C_長さの倍数 = 3;

        /// <summary>
        /// 分岐点から先の長さの下限 (これより短いと、たまたま同じ配列が見つかる)
        /// </summary>
        public const int C_先の最短 = 15;

        /// <summary>
        /// 写しを探す短い配列の長さ
        /// </summary>
        public const int C_窓 = 12;

        /// <summary>
        /// 分岐点から先の短い配列のうち、写しの所に見つかる割合の下限
        /// </summary>
        public const double C_写しの割合 = 0.8D;

        /// <summary>
        /// 写しの所の並びで許すずれ (塩基)
        /// </summary>
        public const int C_許すずれ = 3;

        /// <summary>
        /// 本道の近くとみるずれの上限 (塩基)
        /// </summary>
        public const int C_近くの上限 = 100;

        /// <summary>
        /// 刈って組み直す回数の上限
        /// </summary>
        public const int C_最大の回数 = 3;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 先が別の所の写しの行き止まりの枝を刈り、unitig を組み直す
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (刈ったら組み直したものに変わる)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (刈った k-mer はここから消える)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_Isアンプリコン">タイル状のアンプリコンのデータか (真なら、プライマーの長さ以下の枝を深さによらず刈る)</param>
        /// <returns>刈った枝の、分岐点の向こうの道の頭 (どの配列に付いていたかを数えるため)</returns>
        public static List<string> V_刈る(ref List<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, bool p_Isアンプリコン = false)
        {
            List<string> l_結果 = [];
            for (var l_回 = 0; l_回 < C_最大の回数; l_回++)
            {
                var l_候補 = Get_候補(p_unitig群, p_索引, p_Isアンプリコン);
                var l_深さ群 = p_深さ計.Get_深さ群([.. l_候補.SelectMany(static x => new[] { x.A_枝, x.A_道の頭, })]);
                var l_刈った数 = 0;
                for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
                {
                    var (l_枝, l_道の頭, l_Is近く) = l_候補[l_番];
                    var (l_枝の深さ, l_道の深さ) = (l_深さ群[2 * l_番].A_合計, l_深さ群[(2 * l_番) + 1].A_合計);
                    var l_Isプライマー = p_Isアンプリコン && l_枝.Length - (p_索引.A_k長 - 1) <= TipClipper.C_プライマーの長さ;
                    if (!l_Isプライマー && (l_枝の深さ >= l_道の深さ || (l_Is近く && l_枝の深さ > TipClipper.C_通す割合の上限 * (l_枝の深さ + l_道の深さ))))
                    {
                        continue;
                    }

                    TipClipper.V_除去_枝(p_索引, l_枝);
                    l_結果.Add(l_道の頭);
                    l_刈った数++;
                    Logger.V_出力(メッセージID.渡りの枝を刈った, l_枝.Length - (p_索引.A_k長 - 1), l_枝の深さ, l_道の深さ);
                }

                if (l_刈った数 == 0)
                {
                    break;
                }

                p_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 刈る枝の候補を集める (索引は変えない、深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_Isアンプリコン">タイル状のアンプリコンのデータか</param>
        /// <returns>枝 (分岐点から外へ向かう向き)、分岐点の向こうで最も深い道の頭 (2k-1 塩基まで)、写しの所が本道の近くか</returns>
        internal static List<(string A_枝, string A_道の頭, bool A_Is近く)> Get_候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, bool p_Isアンプリコン = false)
        {
            var l_k長 = p_索引.A_k長;
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, l_k長);
            List<(string A_枝, string A_道)> l_枝群 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > C_長さの倍数 * l_k長 || l_unitig.Length - (l_k長 - 1) < C_先の最短 || CircularGenomeResolver.Is環に閉じる(l_unitig, l_k長))
                {
                    continue;
                }

                foreach (var l_枝 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (TipClipper.Get_続き(l_始まり, l_枝, l_k長).Count == 0
                        && TipClipper.Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長).Count > 0
                        && TipClipper.Get_最も深い道(l_始まり, l_枝, p_索引) is { } l_道
                        && TipClipper.Is先まで続く(l_始まり, l_道, l_枝.Length + l_k長, l_k長))
                    {
                        l_枝群.Add((l_枝, l_道));
                    }
                }
            }

            if (l_枝群.Count == 0)
            {
                return [];
            }

            var l_先群 = l_枝群.Select(x => x.A_枝[(l_k長 - 1)..]).ToList();
            var l_写し群 = Get_写しの所(l_先群, [.. p_unitig群.Where(x => x.Length >= C_長さの倍数 * l_k長)]);
            List<(string A_枝, string A_道の頭, bool A_Is近く)> l_候補 = [];
            for (var l_番 = 0; l_番 < l_枝群.Count; l_番++)
            {
                if (p_Isアンプリコン && l_先群[l_番].Length <= TipClipper.C_プライマーの長さ)
                {
                    var l_プライマーの道 = TipClipper.Get_延ばした道(l_始まり, l_枝群[l_番].A_道, (2 * l_k長) - 1, l_k長);
                    l_候補.Add((l_枝群[l_番].A_枝, l_プライマーの道[..Math.Min(l_プライマーの道.Length, (2 * l_k長) - 1)], false));
                    continue;
                }

                // 分岐点の側に続きのない写し (次の配列の頭) が 1 つでもあれば、本物の続きかもしれないので刈らない
                if (l_写し群[l_番].Count == 0 || l_写し群[l_番].Any(x => x < l_k長 - 1))
                {
                    continue;
                }

                var (l_枝, l_道) = l_枝群[l_番];
                var l_延ばした道 = TipClipper.Get_延ばした道(l_始まり, l_道, l_枝.Length + C_近くの上限, l_k長);
                var l_手前 = TipClipper.Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長).OrderByDescending(static x => x.Length).ThenBy(static x => x, StringComparer.Ordinal).First();
                l_手前 = Util.V_逆相補(l_手前[..Math.Min(l_手前.Length, C_近くの上限 + l_枝.Length)]);
                var l_ずれ群 = Get_写しの所([l_先群[l_番]], [l_手前 + l_延ばした道[(l_k長 - 1)..Math.Min(l_延ばした道.Length, l_枝.Length + C_近くの上限)]], p_Is順だけ: true)[0].Select(x => Math.Abs(x - l_手前.Length)).ToList();
                if (l_ずれ群.Contains(0))
                {
                    continue;
                }

                l_候補.Add((l_枝, l_延ばした道[..Math.Min(l_延ばした道.Length, (2 * l_k長) - 1)], l_ずれ群.Any(static x => x <= C_近くの上限)));
            }

            return l_候補;
        }

        /// <summary>
        /// 配列ごとに、C_窓 塩基の配列の C_写しの割合 以上が、ずれ C_許すずれ 塩基までの 1 か所に並ぶ所を探す
        /// </summary>
        /// <param name="p_先群">探す配列</param>
        /// <param name="p_相手群">探される配列 (両方の向きで見る)</param>
        /// <param name="p_Is順だけ">真なら、相手は順の向きだけ見る</param>
        /// <returns>配列ごとの、写しの所の始まり (相手をその向きにしたときの位置。相手の頭より前なら負)</returns>
        internal static List<List<int>> Get_写しの所(IReadOnlyList<string> p_先群, IReadOnlyList<string> p_相手群, bool p_Is順だけ = false)
        {
            Dictionary<string, List<(int A_番, int A_位置)>> l_窓群 = new(StringComparer.Ordinal);
            for (var l_番 = 0; l_番 < p_先群.Count; l_番++)
            {
                for (var l_位置 = 0; l_位置 + C_窓 <= p_先群[l_番].Length; l_位置++)
                {
                    var l_窓 = p_先群[l_番].Substring(l_位置, C_窓);
                    if (!l_窓群.TryGetValue(l_窓, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_窓群[l_窓] = l_一覧;
                    }

                    l_一覧.Add((l_番, l_位置));
                }
            }

            var l_引く表 = l_窓群.GetAlternateLookup<ReadOnlySpan<char>>();
            var l_結果 = p_先群.Select(static _ => new List<int>()).ToList();
            foreach (var l_相手 in p_相手群)
            {
                foreach (var l_向き in p_Is順だけ ? [l_相手] : new[] { l_相手, Util.V_逆相補(l_相手), })
                {
                    // 配列ごとに、並びの始まり → その並びで見つかった窓の位置
                    Dictionary<int, SortedDictionary<int, HashSet<int>>> l_並び = [];
                    for (var l_位置 = 0; l_位置 + C_窓 <= l_向き.Length; l_位置++)
                    {
                        if (!l_引く表.TryGetValue(l_向き.AsSpan(l_位置, C_窓), out var l_一覧))
                        {
                            continue;
                        }

                        foreach (var (l_番, l_窓の位置) in l_一覧)
                        {
                            _ = l_並び.TryAdd(l_番, []);
                            _ = l_並び[l_番].TryAdd(l_位置 - l_窓の位置, []);
                            _ = l_並び[l_番][l_位置 - l_窓の位置].Add(l_窓の位置);
                        }
                    }

                    foreach (var (l_番, l_始まり群) in l_並び)
                    {
                        var l_下限 = C_写しの割合 * (p_先群[l_番].Length - C_窓 + 1);
                        l_結果[l_番].AddRange(l_始まり群.Where(x => l_始まり群.Where(y => Math.Abs(y.Key - x.Key) <= C_許すずれ).SelectMany(static y => y.Value).Distinct().Count() >= l_下限).Select(static x => x.Key));
                    }
                }
            }

            return l_結果;
        }

        #endregion
    }
}
