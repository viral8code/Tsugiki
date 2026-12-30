using System.Runtime.InteropServices;
using Tsugiki.Commons;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// リード対で隣が 1 つに決まる unitig どうしを、グラフの道か近くのリードの k-mer の道で繋ぐ
    /// </summary>
    /// <remarks>
    /// k-1 塩基以上の短い反復で道が分かれ、両側の固有の配列を 1 本で含むリードがない所は、SpanningReadJoiner では繋げない。
    /// 挿入長はリードより長いので、リード対で相手を決め、間の配列は k-1 塩基の重なりで続く短い unitig の道で埋める。
    /// 道がなければ、両端の近くに乗る対のリードだけで k-mer を数えて辿る (最も太い道よりずっと浅い k-mer は読み誤りとみて辿らない)。どちらも、道がちょうど 1 本のときだけ繋ぐ (縦の繰り返しの回数や株の違いで割れる所は切ったまま)。
    /// 末端反復や潰れた反復は、外側の写しの先に配列がないと、両側とも相手が 1 つに決まる。
    /// 両方を繋ぐと、ゲノムの後ろと前が反復を挟んで続いてしまうので、両隣より深い区間の両側はどちらも繋がない。
    /// </remarks>
    internal static class PairLinkJoiner
    {
        #region 定数

        /// <summary>
        /// リードの位置を決める目印の長さ (リードの頭から取る)
        /// </summary>
        public const int C_目印の長さ = 25;

        /// <summary>
        /// 目印を置く、端からの距離の上限 (塩基)
        /// </summary>
        public const int C_端からの上限 = 1_000;

        /// <summary>
        /// 繋ぐのに要る組の数の下限
        /// </summary>
        public const int C_組の下限 = 5;

        /// <summary>
        /// 繋ぐのに要る、組の位置の種類の下限 (同じ断片の写しだけで決めない)
        /// </summary>
        public const int C_位置の種類の下限 = 3;

        /// <summary>
        /// 端から別の端へ渡る組 (相手の短い配列を飛び越したものを除く) のうち、同じ相手へ渡る割合の下限
        /// </summary>
        public const double C_相手の割合 = 0.9D;

        /// <summary>
        /// 同じ配列の反対の端へ渡る組を相手に数えないのに要る、相手へ渡る組の数の、それに対する倍率の下限
        /// </summary>
        public const int C_自分の両端に対する倍率 = 2;

        /// <summary>
        /// 挿入長を見積もるのに要る組の数の下限
        /// </summary>
        public const int C_挿入長を見る組の下限 = 100;

        /// <summary>
        /// 挿入長の幅の下と上 (小さいほうからの割合)
        /// </summary>
        public const double C_挿入長の幅の端 = 0.05D;

        /// <summary>
        /// 端までの長さの和が、挿入長の幅の上をどれだけ超えてよいか (塩基)
        /// </summary>
        public const int C_挿入長の余裕 = 100;

        /// <summary>
        /// 読む組の数の上限
        /// </summary>
        public const int C_読む組の上限 = 3_000_000;

        /// <summary>
        /// 近くのリードだけで辿るときの、k-mer の出る回数の下限
        /// </summary>
        public const int C_近くのkmerの下限 = 3;

        /// <summary>
        /// 近くのリードだけで辿るとき、最も太い道のいちばん浅い k-mer に対してこの割合に届かない k-mer は、読み誤りとみて辿らない
        /// </summary>
        public const double C_太い道との比 = 0.25D;

        /// <summary>
        /// 1 つの所のために集める組の数の上限
        /// </summary>
        public const int C_集める組の上限 = 5_000;

        /// <summary>
        /// 1 つの端から辿る数の上限 (超えたら道が決まらないとみる)
        /// </summary>
        public const int C_辿る数の上限 = 5_000;

        /// <summary>
        /// 繋ぐ 2 本の深さの比の上限 (超えたら、別の株や別の試料の配列とみる)
        /// </summary>
        public const double C_深さの比の上限 = 5D;

        /// <summary>
        /// 両隣よりこの倍率以上深い区間は、反復とみて両側とも繋がない
        /// </summary>
        public const double C_反復とみる深さの比 = 1.5D;

        /// <summary>
        /// 深さを測る窓の長さの上限 (配列の真ん中から取る)
        /// </summary>
        public const int C_深さの窓の長さ = 1_000;

        /// <summary>
        /// 繰り返す回数の上限 (短い配列を繋ぐと、それを飛び越していた対の相手も決まる)
        /// </summary>
        public const int C_周の上限 = 10;

        /// <summary>
        /// 割れた道を比べる長い k-mer の、k より長くする塩基数の最小
        /// </summary>
        public const int C_長いkの始め = 18;

        /// <summary>
        /// 割れた道を比べる長い k-mer を、次に試すときに長くする塩基数
        /// </summary>
        public const int C_長いkの刻み = 20;

        /// <summary>
        /// 割れた道を比べる長い k-mer の長さの上限 (リードの長さの中央値に対する割合)
        /// </summary>
        public const double C_長いkの上限の割合 = 0.8D;

        /// <summary>
        /// 道を 1 本に決めるのに要る、道の上の長い k-mer がリードに出る回数の最小値の下限
        /// </summary>
        public const int C_道の支えの下限 = 10;

        /// <summary>
        /// 2 番目の道の支えが 1 番目のこの割合以下なら、2 番目の道はリードに実在しないとみる
        /// </summary>
        public const double C_実在しない道の割合 = 0.03D;

        /// <summary>
        /// 数え上げる道の数の上限 (超えたら決めない)
        /// </summary>
        public const int C_並べる道の上限 = 500;

        /// <summary>
        /// 道を数え上げるときに辿る歩数の上限 (超えたら決めない)
        /// </summary>
        public const int C_並べる歩数の上限 = 200_000;

        /// <summary>
        /// リードの長さの中央値を見るリード対の数
        /// </summary>
        private const int C_長さを見る組の数 = 5_000;

        #endregion

        #region 型

        /// <summary>
        /// 周をまたいで使い回すもの (リードを周ごとに読み直さない)
        /// </summary>
        private sealed class 控え
        {
            /// <summary>
            /// リード対の、それぞれの頭の目印を詰めた値
            /// </summary>
            public required List<(ulong A_順, ulong A_逆)> A_頭の対群 { get; init; }

            /// <summary>
            /// 配列 → 深さ
            /// </summary>
            public Dictionary<string, double> A_深さ { get; } = new(StringComparer.Ordinal);

            /// <summary>
            /// 近くのリードで辿っても道が決まらなかった、端の k-mer の組
            /// </summary>
            public HashSet<(string A_始め, string A_終わり)> A_決まらない所 { get; } = [];

            /// <summary>
            /// 道が割れていて、長い k-mer でも 1 本に決まらなかった、端の k-mer の組
            /// </summary>
            public HashSet<(string A_始め, string A_終わり)> A_割れたままの所 { get; } = [];
        }

        /// <summary>
        /// 目印の置き場所
        /// </summary>
        /// <param name="A_番号">長い unitig の番号</param>
        /// <param name="A_位置">順向きの配列での始まり</param>
        /// <param name="A_Is逆">逆相補の向きか</param>
        internal readonly record struct 置き場所(int A_番号, int A_位置, bool A_Is逆);

        /// <summary>
        /// 繋ぐ端の組。端の番号は、unitig の番号 × 2 (末尾) と、× 2 + 1 (頭)
        /// </summary>
        /// <param name="A_端1">番号の小さい端</param>
        /// <param name="A_端2">番号の大きい端</param>
        /// <param name="A_組数">渡る組の数</param>
        /// <param name="A_長さの和">端までの長さの和の中央値</param>
        internal sealed record 候補(int A_端1, int A_端2, int A_組数, int A_長さの和)
        {
            /// <summary>
            /// 端 1 の外側へ、端 2 の配列の内側まで続く塩基 (端 2 の配列と重なる k-1 塩基は含まない)
            /// </summary>
            public string? A_間 { get; set; }

            /// <summary>
            /// 端 2 の配列の頭から、端 1 の配列と間の配列の末尾に重なる塩基数
            /// </summary>
            public int A_重なり { get; set; }

            /// <summary>
            /// グラフの道で繋ぐか (偽なら近くのリードの k-mer)
            /// </summary>
            public bool A_Isグラフの道 { get; set; }

            /// <summary>
            /// 割れた道のうち、長い k-mer がリードにそろう 1 本で繋ぐか
            /// </summary>
            public bool A_Is長いkmerの道 { get; set; }
        }

        /// <summary>
        /// 入口と出口が同じ数だけある反復
        /// </summary>
        /// <param name="A_配列">反復の配列</param>
        /// <param name="A_入口群">反復の頭へ続く配列 (反復へ向かう向き)</param>
        /// <param name="A_出口群">反復の末尾から続く配列 (反復から出る向き)</param>
        private sealed record 反復(string A_配列, List<string> A_入口群, List<string> A_出口群);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リード対で隣が決まる unitig を繋ぐ
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_組の列">間引く前のリード対を、頭から読み直す手段</param>
        /// <param name="p_深さを測る">配列ごとの、k-mer の深さの中央値を測る手段</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (両側の k 塩基ずつを含む)</param>
        /// <param name="p_頭の対群">読んだリード対の頭を残す先 (後の段が使い回す。要らなければ null)</param>
        /// <returns>繋いだ後の unitig 群 (序数順)。繋いだ配列に丸ごと含まれる短い unitig は除く。繋ぐ所がなければ元のまま</returns>
        public static List<string> Get_繋いだunitig群(IReadOnlyList<string> p_unitig群, int p_k長, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_組の列, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, out List<string> p_繋いだ所, List<(ulong A_順, ulong A_逆)>? p_頭の対群 = null)
        {
            p_繋いだ所 = [];
            List<string> l_今 = [.. p_unitig群];
            var l_控え = new 控え { A_頭の対群 = p_頭の対群 ?? [], };
            for (var l_周 = 0; l_周 < C_周の上限; l_周++)
            {
                var l_次 = Get_1周繋いだunitig群(l_今, p_k長, p_組の列, p_深さを測る, l_控え, p_繋いだ所);
                if (l_次 is null)
                {
                    break;
                }

                l_今 = l_次;
            }

            // 間に使った短い配列は、次の周の道にも要るので、最後にまとめて除く
            if (p_繋いだ所.Count > 0)
            {
                l_今 = Get_含まれる小片を除いたunitig群(p_unitig群, l_今, p_k長);
            }

            return Get_反復を通したunitig群(l_今, p_k長, p_組の列, p_深さを測る, l_控え, p_繋いだ所) ?? l_今;
        }

        /// <summary>
        /// リード対の、それぞれの頭の目印を詰めた値を集める (どちらかの目印が取れない組は除く)
        /// </summary>
        /// <param name="p_組の列">リード対</param>
        /// <returns>詰めた値の組 (読む組の上限まで)</returns>
        public static IEnumerable<(ulong A_順, ulong A_逆)> Get_頭の対群(IEnumerable<(string A_順リード, string A_逆リード)> p_組の列)
        {
            foreach (var (l_順リード, l_逆リード) in p_組の列.Take(C_読む組の上限))
            {
                if (Get_頭の値(l_順リード) is { } l_順の値 && Get_頭の値(l_逆リード) is { } l_逆の値)
                {
                    yield return (l_順の値, l_逆の値);
                }
            }
        }

        /// <summary>
        /// 始めから終わりまでの道が、長さの上限の中でちょうど 1 本かを調べる
        /// </summary>
        /// <remarks>
        /// 始めから辿れる点と、終わりから逆に辿れる点の両方に入る点だけを残す。そこを通る道の長さが上限に収まる枝が、どの点からも 1 本だけなら、道は 1 本。
        /// 行き止まりの枝は残らない。輪は、もう 1 周する道が上限に収まれば枝が 2 本になる。
        /// </remarks>
        /// <typeparam name="T">点の型</typeparam>
        /// <param name="p_始め">始めの点</param>
        /// <param name="p_終わり">終わりの点</param>
        /// <param name="p_次">点から続く点</param>
        /// <param name="p_前">点へ続く点</param>
        /// <param name="p_長さ">点を通ると増える塩基数 (1 以上)</param>
        /// <param name="p_上限">始めと終わりのほかの点で増える塩基数の上限</param>
        /// <returns>道 (始めと終わりを除く。1 本に決まらなければ null) と、道が 1 本でもあるか</returns>
        public static (List<T>? A_道, bool A_Is着く) Get_ただ1つの道<T>(T p_始め, T p_終わり, Func<T, IEnumerable<T>> p_次, Func<T, IEnumerable<T>> p_前, Func<T, int> p_長さ, int p_上限)
            where T : notnull
        {
            var l_同じ = EqualityComparer<T>.Default;
            if (Get_近さ(p_始め, p_終わり, p_次) is not { } l_行き || Get_近さ(p_終わり, p_始め, p_前) is not { } l_戻り)
            {
                // 辿る数が多すぎる所は、道が何本もあるとみる
                return (null, true);
            }

            if (!l_行き.ContainsKey(p_終わり))
            {
                return (null, false);
            }

            List<T> l_道 = [];
            var l_今 = p_始め;
            while (true)
            {
                // 近さは、その点までに増えた塩基数 (その点自身を含む)。終わりの点は増えないものとして数える
                var l_枝 = p_次(l_今).Distinct().Where(x => l_同じ.Equals(x, p_終わり) || (!l_同じ.Equals(x, p_始め) && l_戻り.TryGetValue(x, out var l_残り) && l_行き.GetValueOrDefault(l_今) + l_残り <= p_上限)).ToList();
                if (l_枝.Count != 1)
                {
                    return (null, true);
                }

                if (l_同じ.Equals(l_枝[0], p_終わり))
                {
                    return (l_道, true);
                }

                l_今 = l_枝[0];
                l_道.Add(l_今);
            }

            Dictionary<T, int>? Get_近さ(T p_出発, T p_相手, Func<T, IEnumerable<T>> p_隣)
            {
                Dictionary<T, int> l_近さ = new() { [p_出発] = 0, };
                var l_待ち = new PriorityQueue<T, int>();
                l_待ち.Enqueue(p_出発, 0);
                while (l_待ち.TryDequeue(out var l_点, out var l_長さ))
                {
                    if (l_長さ > l_近さ[l_点] || l_同じ.Equals(l_点, p_相手))
                    {
                        continue;
                    }

                    foreach (var l_隣 in p_隣(l_点))
                    {
                        var l_先 = l_長さ + (l_同じ.Equals(l_隣, p_相手) ? 0 : p_長さ(l_隣));
                        if (l_先 > p_上限 || (l_近さ.TryGetValue(l_隣, out var l_前の長さ) && l_前の長さ <= l_先))
                        {
                            continue;
                        }

                        l_近さ[l_隣] = l_先;
                        l_待ち.Enqueue(l_隣, l_先);
                    }

                    if (l_近さ.Count > C_辿る数の上限)
                    {
                        return null;
                    }
                }

                return l_近さ;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 回だけ、対の数えから繋ぐ所を決めて繋ぐ
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_組の列">リード対を読み直す手段</param>
        /// <param name="p_深さを測る">深さを測る手段</param>
        /// <param name="p_控え">前の周までに読んだもの (ここに足す)</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (ここに足す)</param>
        /// <returns>繋いだ後の unitig 群。繋ぐ所がなければ null</returns>
        private static List<string>? Get_1周繋いだunitig群(List<string> p_unitig群, int p_k長, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_組の列, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, 控え p_控え, List<string> p_繋いだ所)
        {
            // 縦の繰り返しの単位も頭と末尾が同じなので、環とみて外すのは、ほかの配列に続かないものだけ
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, p_k長);
            var l_長い群 = p_unitig群.Where(x => x.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長 && (!CircularGenomeResolver.Is環に閉じる(x, p_k長) || Hasほかの続き(x))).ToList();
            if (l_長い群.Count < 2)
            {
                return null;
            }

            if (p_控え.A_頭の対群.Count == 0)
            {
                p_控え.A_頭の対群.AddRange(Get_頭の対群(p_組の列()));
            }

            var l_端群 = l_長い群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }).ToList();
            var l_目印 = Get_目印(l_長い群, p_unitig群);
            var (l_候補群, l_下, l_上) = Get_候補群(l_長い群, l_目印, p_控え.A_頭の対群);
            if (l_候補群.Count == 0)
            {
                return null;
            }

            var (l_道なし, l_割れた群) = V_決める_グラフの道(l_候補群, l_端群, l_始まり, p_k長, l_上);
            V_決める_長いkmerの道(l_割れた群, l_端群, l_始まり, p_k長, l_上, p_組の列, p_控え);
            V_決める_近くのリードの道(l_道なし, l_端群, l_長い群, l_目印, p_k長, l_上, p_組の列, p_控え);
            // 選んだ道の長さが挿入長と合わない所は、対の数えが別の写しのものとみる
            var l_決まった群 = l_候補群.Where(x => x.A_間 is not null && x.A_長さの和 + x.A_間.Length - x.A_重なり >= l_下 && x.A_長さの和 + x.A_間.Length - x.A_重なり <= l_上).ToList();
            if (l_決まった群.Count == 0)
            {
                return null;
            }

            return Get_端を繋いだunitig群(p_unitig群, l_長い群, l_端群, l_決まった群, p_k長, p_控え.A_深さ, p_深さを測る, p_繋いだ所, static x => $"リード対 {x.A_組数} 組が結ぶ", static x => x.A_Is長いkmerの道 ? "割れた道のうち、長い k-mer がリードにそろう" : x.A_Isグラフの道 ? "k-mer の繋がりの" : "近くのリードの k-mer の");

            bool Hasほかの続き(string p_配列)
            {
                return new[] { p_配列, Util.V_逆相補(p_配列), }.Any(x => l_始まり.TryGetValue(x[^(p_k長 - 1)..], out var l_一覧) && l_一覧.Any(y => !string.Equals(UnitigBuilder.Get_正規向き(x), UnitigBuilder.Get_正規向き(y), StringComparison.Ordinal)));
            }
        }

        /// <summary>
        /// 入口と出口の組がリード対で 1 対 1 に決まる反復を、写しごとに通して繋ぐ
        /// </summary>
        /// <remarks>
        /// 何か所かの写しが 1 本に潰れた反復が 3k 塩基以上あると、その反復も対の相手に数えられ、間に長い配列がある道にもなるので、上の周では繋がらない。
        /// そこで反復を外して対を数え直す。写しの数だけある組がすべて決まるときだけ繋ぎ、1 つでも決まらない反復には触らない。
        /// </remarks>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_組の列">リード対を読み直す手段</param>
        /// <param name="p_深さを測る">深さを測る手段</param>
        /// <param name="p_控え">前の周までに読んだもの (ここに足す)</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (ここに足す)</param>
        /// <returns>繋いだ後の unitig 群 (使い切った反復は除く)。繋ぐ所がなければ null</returns>
        private static List<string>? Get_反復を通したunitig群(List<string> p_unitig群, int p_k長, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_組の列, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, 控え p_控え, List<string> p_繋いだ所)
        {
            using var l_計測 = new StageTimer("pair repeats");
            var l_反復群 = Get_反復群(p_unitig群, p_k長);
            if (l_反復群.Count == 0)
            {
                return null;
            }

            if (p_控え.A_頭の対群.Count == 0)
            {
                p_控え.A_頭の対群.AddRange(Get_頭の対群(p_組の列()));
            }

            // 挿入長の幅は、反復を外しても外さなくてもほとんど変わらないので、先に測って長すぎる反復を落とす
            var l_全部の長い群 = p_unitig群.Where(x => x.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長).ToList();
            var (_, _, l_長さの上限) = Get_候補群(l_全部の長い群, Get_目印(l_全部の長い群, p_unitig群), p_控え.A_頭の対群);
            _ = l_反復群.RemoveAll(x => x.A_配列.Length > l_長さの上限);
            var l_反復の配列 = l_反復群.Select(static x => x.A_配列).ToHashSet(StringComparer.Ordinal);
            _ = l_反復群.RemoveAll(x => x.A_入口群.Concat(x.A_出口群).Any(y => l_反復の配列.Contains(UnitigBuilder.Get_正規向き(y))));
            if (l_反復群.Count == 0)
            {
                return null;
            }

            l_反復の配列 = l_反復群.Select(static x => x.A_配列).ToHashSet(StringComparer.Ordinal);
            var l_長い群 = l_全部の長い群.Where(x => !l_反復の配列.Contains(UnitigBuilder.Get_正規向き(x))).ToList();
            var l_端群 = l_長い群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }).ToList();
            var l_端の番号 = Enumerable.Range(0, l_端群.Count).GroupBy(x => l_端群[x], StringComparer.Ordinal).ToDictionary(static x => x.Key, static x => x.First(), StringComparer.Ordinal);
            var (l_候補群, l_下, l_上) = Get_候補群(l_長い群, Get_目印(l_長い群, p_unitig群), p_控え.A_頭の対群);
            var l_候補の表 = l_候補群.ToDictionary(static x => (x.A_端1, x.A_端2));

            List<(反復 A_反復, List<候補> A_組群)> l_決まった群 = [];
            foreach (var l_反復 in l_反復群)
            {
                List<候補> l_組群 = [];
                foreach (var (l_入口, l_出口) in l_反復.A_入口群.SelectMany(_ => l_反復.A_出口群, static (x, y) => (x, y)))
                {
                    var (l_端1, l_端2) = (l_端の番号[l_入口], l_端の番号[l_出口] ^ 1);
                    if (!l_候補の表.TryGetValue((Math.Min(l_端1, l_端2), Math.Max(l_端1, l_端2)), out var l_候補))
                    {
                        continue;
                    }

                    var l_長さ = l_候補.A_長さの和 + l_反復.A_配列.Length - (2 * (p_k長 - 1));
                    if (l_長さ >= l_下 && l_長さ <= l_上)
                    {
                        l_候補.A_間 = (l_端1 < l_端2 ? l_反復.A_配列 : Util.V_逆相補(l_反復.A_配列))[(p_k長 - 1)..];
                        l_候補.A_重なり = p_k長 - 1;
                        l_候補.A_Isグラフの道 = true;
                        l_組群.Add(l_候補);
                    }
                }

                // 組の数が写しの数と同じで、どの端も 1 回ずつなら、入口と出口は 1 対 1 に決まっている
                if (l_組群.Count == l_反復.A_入口群.Count && l_組群.SelectMany(static x => new[] { x.A_端1, x.A_端2, }).Distinct().Count() == 2 * l_組群.Count)
                {
                    l_決まった群.Add((l_反復, l_組群));
                }
            }

            if (l_決まった群.Count == 0)
            {
                return null;
            }

            HashSet<候補> l_繋いだ組 = [];
            var l_結果 = Get_端を繋いだunitig群(p_unitig群, l_長い群, l_端群, [.. l_決まった群.SelectMany(static x => x.A_組群)], p_k長, p_控え.A_深さ, p_深さを測る, p_繋いだ所, static x => $"リード対 {x.A_組数} 組が結ぶ", static _ => "入口と出口の組が 1 対 1 に決まる反復の", [.. l_決まった群.Select(static x => x.A_組群)], l_繋いだ組);
            if (l_結果 is null)
            {
                return null;
            }

            var l_使い切った = l_決まった群.Where(x => x.A_組群.All(l_繋いだ組.Contains)).Select(static x => x.A_反復.A_配列).ToHashSet(StringComparer.Ordinal);
            return [.. l_結果.Where(x => !l_使い切った.Contains(UnitigBuilder.Get_正規向き(x)))];
        }

        /// <summary>
        /// 入口と出口が同じ数 (2 つ以上) あり、どれも長く、その反復だけに続く配列を集める
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>反復 (配列は正規の向き)</returns>
        private static List<反復> Get_反復群(List<string> p_unitig群, int p_k長)
        {
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, p_k長);
            List<反復> l_結果 = [];
            foreach (var l_配列 in p_unitig群.Where(x => x.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長).Select(UnitigBuilder.Get_正規向き))
            {
                var (l_出口群, l_逆の入口群) = (Get_次(l_配列), Get_次(Util.V_逆相補(l_配列)));
                if (l_出口群.Count < 2 || l_出口群.Count != l_逆の入口群.Count)
                {
                    continue;
                }

                // 末尾が反復に続く端は、入口も出口も、反復のほかに続く先がなく、すべて別の端であること
                var l_端群 = l_逆の入口群.Concat(l_出口群).Select(Util.V_逆相補).ToList();
                if (l_端群.Distinct(StringComparer.Ordinal).Count() == l_端群.Count
                    && l_端群.All(x => x.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長 && Get_次(x).Count == 1 && !string.Equals(UnitigBuilder.Get_正規向き(x), l_配列, StringComparison.Ordinal)))
                {
                    l_結果.Add(new 反復(l_配列, [.. l_逆の入口群.Select(Util.V_逆相補)], l_出口群));
                }
            }

            return l_結果;

            List<string> Get_次(string p_配列)
            {
                return l_始まり.TryGetValue(p_配列[^(p_k長 - 1)..], out var l_一覧) ? l_一覧 : [];
            }
        }

        /// <summary>
        /// 決まった端の組のうち、深さの合うものを繋ぐ (リード対の段と、k を下げて繋ぐ段が使う)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_長い群">長い unitig</param>
        /// <param name="p_端群">端が末尾になる向きの配列</param>
        /// <param name="p_決まった群">間の配列の決まった端の組</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_深さの控え">配列 → 深さ (測ったものをここに足す)</param>
        /// <param name="p_深さを測る">深さを測る手段</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (ここに足す)</param>
        /// <param name="p_根拠">ログに書く、相手を決めた根拠</param>
        /// <param name="p_道の種類">ログに書く、道の種類</param>
        /// <param name="p_まとまり群">すべて繋がるときだけ繋ぐ組のまとまり (なければ null)</param>
        /// <param name="p_繋いだ組">繋いだ組を残す先 (要らなければ null)</param>
        /// <returns>繋いだ後の unitig 群。繋ぐ所がなければ null</returns>
        internal static List<string>? Get_端を繋いだunitig群(List<string> p_unitig群, List<string> p_長い群, List<string> p_端群, List<候補> p_決まった群, int p_k長, Dictionary<string, double> p_深さの控え, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, List<string> p_繋いだ所, Func<候補, string> p_根拠, Func<候補, string> p_道の種類, List<List<候補>>? p_まとまり群 = null, HashSet<候補>? p_繋いだ組 = null)
        {
            var l_番号群 = p_決まった群.SelectMany(static x => new[] { x.A_端1 >> 1, x.A_端2 >> 1, }).Distinct().Order().ToList();
            var l_測る群 = l_番号群.Select(x => p_長い群[x]).Where(x => !p_深さの控え.ContainsKey(x)).ToList();
            foreach (var (l_配列, l_値) in l_測る群.Count == 0 ? [] : l_測る群.Zip(p_深さを測る([.. l_測る群.Select(static x => Get_真ん中(x, C_深さの窓の長さ))])))
            {
                p_深さの控え[l_配列] = l_値;
            }

            var l_深さ = l_番号群.ToDictionary(static x => x, x => p_深さの控え[p_長い群[x]]);
            var l_相手 = Get_繋ぎ(p_決まった群, l_深さ);
            // 深さや輪の決まりで一部だけが外れるまとまりは、まとまりごと外して選び直す
            var l_残り = p_まとまり群 ?? [];
            while (l_残り.Find(x => !x.All(l_相手.ContainsValue)) is { } l_外す)
            {
                l_残り = [.. l_残り.Where(x => x != l_外す)];
                l_相手 = Get_繋ぎ([.. l_残り.SelectMany(static x => x)], l_深さ);
            }

            if (l_相手.Count == 0)
            {
                return null;
            }

            p_繋いだ組?.UnionWith(l_相手.Values);

            foreach (var l_繋ぎ in l_相手.Values.Distinct().OrderBy(static x => x.A_端1))
            {
                var (l_前, l_後) = (p_端群[l_繋ぎ.A_端1], p_端群[l_繋ぎ.A_端2 ^ 1]);
                p_繋いだ所.Add(l_前[^p_k長..] + l_繋ぎ.A_間 + l_後[l_繋ぎ.A_重なり..Math.Min(l_後.Length, l_繋ぎ.A_重なり + p_k長)]);
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] {p_根拠(l_繋ぎ)} {l_前.Length} bp と {l_後.Length} bp の配列を、{p_道の種類(l_繋ぎ)}ただ 1 つの道で繋いだ (間 {l_繋ぎ.A_間!.Length - l_繋ぎ.A_重なり} bp、深さ {l_深さ[l_繋ぎ.A_端1 >> 1]:F0} と {l_深さ[l_繋ぎ.A_端2 >> 1]:F0})"));
            }

            List<string> l_結果 = [];
            HashSet<int> l_使った = [];
            for (var l_始め = 0; l_始め < p_端群.Count; l_始め++)
            {
                if (!l_相手.ContainsKey(l_始め) || l_相手.ContainsKey(l_始め ^ 1) || l_使った.Contains(l_始め >> 1))
                {
                    continue;
                }

                var l_端 = l_始め;
                var l_配列 = p_端群[l_端];
                var (l_長さの和, l_深さの和) = ((double)l_配列.Length, l_配列.Length * l_深さ[l_端 >> 1]);
                _ = l_使った.Add(l_端 >> 1);
                while (l_相手.TryGetValue(l_端, out var l_繋ぎ))
                {
                    var l_Is順 = l_繋ぎ.A_端1 == l_端;
                    var l_次の端 = (l_Is順 ? l_繋ぎ.A_端2 : l_繋ぎ.A_端1) ^ 1;
                    // 逆から辿るときは、間の配列に含まれる重なりを付け替える
                    l_配列 += l_Is順 ? l_繋ぎ.A_間 + p_端群[l_次の端][l_繋ぎ.A_重なり..] : Get_逆の続き(l_繋ぎ, p_端群);
                    l_端 = l_次の端;
                    l_長さの和 += p_端群[l_端].Length;
                    l_深さの和 += p_端群[l_端].Length * l_深さ[l_端 >> 1];
                    _ = l_使った.Add(l_端 >> 1);
                }

                l_結果.Add(UnitigBuilder.Get_正規向き(l_配列));
                p_深さの控え[l_結果[^1]] = l_深さの和 / l_長さの和;
            }

            var l_除く = l_使った.Select(x => p_長い群[x]).ToHashSet(StringComparer.Ordinal);
            l_結果.AddRange(p_unitig群.Where(x => !l_除く.Contains(x)));
            l_結果.Sort(StringComparer.Ordinal);
            return l_結果;
        }

        /// <summary>
        /// 繋いだ配列に丸ごと含まれる短い unitig を除く
        /// </summary>
        /// <param name="p_前">繋ぐ前の unitig 群</param>
        /// <param name="p_後">繋いだ後の unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>除いた後の unitig 群 (序数順)</returns>
        internal static List<string> Get_含まれる小片を除いたunitig群(IReadOnlyList<string> p_前, List<string> p_後, int p_k長)
        {
            var l_元 = p_前.ToHashSet(StringComparer.Ordinal);
            var l_含まれる群 = Get_含まれる配列群([.. p_後.Where(x => x.Length < SpanningReadJoiner.C_長さの倍数 * p_k長)], p_後.Where(x => !l_元.Contains(x)).SelectMany(static x => new[] { x, Util.V_逆相補(x), }));
            List<string> l_結果 = [.. p_後.Where(x => !l_含まれる群.Contains(x))];
            l_結果.Sort(StringComparer.Ordinal);
            return l_結果;
        }

        /// <summary>
        /// 短い配列のうち、長い配列のどれかに丸ごと含まれるものを集める
        /// </summary>
        /// <remarks>
        /// 短い配列の頭を、いちばん短いものの長さにそろえて表にし、長い配列を 1 回だけなぞる。頭が合う所だけを全長で比べる。
        /// </remarks>
        /// <param name="p_短い群">短い配列 (空のものは入れない)</param>
        /// <param name="p_長い群">長い配列</param>
        /// <returns>含まれる短い配列</returns>
        internal static HashSet<string> Get_含まれる配列群(List<string> p_短い群, IEnumerable<string> p_長い群)
        {
            HashSet<string> l_含まれる群 = new(StringComparer.Ordinal);
            if (p_短い群.Count == 0)
            {
                return l_含まれる群;
            }

            var l_頭の長さ = p_短い群.Min(static x => x.Length);
            var l_頭の表 = p_短い群.Distinct(StringComparer.Ordinal).GroupBy(x => x[..l_頭の長さ], StringComparer.Ordinal).ToDictionary(static x => x.Key, static x => x.ToList(), StringComparer.Ordinal).GetAlternateLookup<ReadOnlySpan<char>>();
            foreach (var l_長い配列 in p_長い群)
            {
                for (var l_位置 = 0; l_位置 + l_頭の長さ <= l_長い配列.Length; l_位置++)
                {
                    if (!l_頭の表.TryGetValue(l_長い配列.AsSpan(l_位置, l_頭の長さ), out var l_候補群))
                    {
                        continue;
                    }

                    foreach (var l_候補 in l_候補群)
                    {
                        if (l_長い配列.AsSpan(l_位置).StartsWith(l_候補, StringComparison.Ordinal))
                        {
                            _ = l_含まれる群.Add(l_候補);
                        }
                    }
                }
            }

            return l_含まれる群;
        }

        /// <summary>
        /// 繋ぎを端 2 の側から辿るときに、端 2 の配列の後ろに足す塩基
        /// </summary>
        /// <param name="p_繋ぎ">繋ぎ</param>
        /// <param name="p_端群">端が末尾になる向きの配列</param>
        /// <returns>足す塩基</returns>
        private static string Get_逆の続き(候補 p_繋ぎ, List<string> p_端群)
        {
            var l_全体 = p_端群[p_繋ぎ.A_端1] + p_繋ぎ.A_間 + p_端群[p_繋ぎ.A_端2 ^ 1][p_繋ぎ.A_重なり..];
            return Util.V_逆相補(l_全体)[p_端群[p_繋ぎ.A_端2].Length..];
        }

        /// <summary>
        /// 長い unitig の両端の近くで、すべての unitig の中で 1 回だけ出る目印を集める
        /// </summary>
        /// <param name="p_長い群">長い unitig</param>
        /// <param name="p_unitig群">すべての unitig</param>
        /// <returns>詰めた値 (両方の向き) → 置き場所</returns>
        internal static Dictionary<ulong, 置き場所> Get_目印(List<string> p_長い群, List<string> p_unitig群)
        {
            Dictionary<ulong, (置き場所 A_場所, int A_回数)> l_表 = new(KmerComparer.S_共通);
            for (var l_番号 = 0; l_番号 < p_長い群.Count; l_番号++)
            {
                var l_配列 = p_長い群[l_番号];
                var l_逆 = Util.V_逆相補(l_配列);
                for (var l_位置 = 0; l_位置 + C_目印の長さ <= l_配列.Length; l_位置++)
                {
                    if (l_位置 >= C_端からの上限 && l_位置 + C_目印の長さ <= l_配列.Length - C_端からの上限)
                    {
                        l_位置 = l_配列.Length - C_端からの上限 - C_目印の長さ;
                        continue;
                    }

                    if (ReadStartCounter.Get_詰めた値(l_配列, l_位置, C_目印の長さ) is { } l_値 && ReadStartCounter.Get_詰めた値(l_逆, l_配列.Length - l_位置 - C_目印の長さ, C_目印の長さ) is { } l_逆の値)
                    {
                        l_表[l_値] = (new 置き場所(l_番号, l_位置, false), 0);
                        l_表[l_逆の値] = (new 置き場所(l_番号, l_位置, true), 0);
                    }
                }
            }

            foreach (var l_配列 in p_unitig群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }))
            {
                for (var l_位置 = 0; l_位置 + C_目印の長さ <= l_配列.Length; l_位置++)
                {
                    if (ReadStartCounter.Get_詰めた値(l_配列, l_位置, C_目印の長さ) is { } l_値)
                    {
                        ref var l_欄 = ref CollectionsMarshal.GetValueRefOrNullRef(l_表, l_値);
                        if (!System.Runtime.CompilerServices.Unsafe.IsNullRef(ref l_欄))
                        {
                            l_欄.A_回数++;
                        }
                    }
                }
            }

            return l_表.Where(static x => x.Value.A_回数 == 1).ToDictionary(static x => x.Key, static x => x.Value.A_場所, KmerComparer.S_共通);
        }

        /// <summary>
        /// リードの頭の目印を詰めた値にする
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <returns>詰めた値 (短いか、A/C/G/T 以外を含めば null)</returns>
        private static ulong? Get_頭の値(string p_リード)
        {
            return p_リード.Length >= C_目印の長さ ? ReadStartCounter.Get_詰めた値(p_リード, 0, C_目印の長さ) : null;
        }

        /// <summary>
        /// リードの頭の目印から、置き場所を引く
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <param name="p_目印">目印の表</param>
        /// <returns>置き場所 (決まらなければ null)</returns>
        private static 置き場所? Get_置き場所(string p_リード, Dictionary<ulong, 置き場所> p_目印)
        {
            return Get_頭の値(p_リード) is { } l_値 && p_目印.TryGetValue(l_値, out var l_場所) ? l_場所 : null;
        }

        /// <summary>
        /// 読む向きの先にある端と、リードの頭からそこまでの長さ
        /// </summary>
        /// <param name="p_場所">リードの置き場所</param>
        /// <param name="p_長い群">長い unitig</param>
        /// <returns>端の番号と長さ</returns>
        private static (int A_端, int A_長さ) Get_先の端(置き場所 p_場所, List<string> p_長い群)
        {
            return p_場所.A_Is逆 ? ((p_場所.A_番号 * 2) + 1, p_場所.A_位置 + C_目印の長さ) : (p_場所.A_番号 * 2, p_長い群[p_場所.A_番号].Length - p_場所.A_位置);
        }

        /// <summary>
        /// 端から端へ渡る組を数え、相手が 1 つに決まる端の組と、挿入長の幅を求める
        /// </summary>
        /// <param name="p_長い群">長い unitig</param>
        /// <param name="p_目印">目印の表</param>
        /// <param name="p_頭の対群">リード対の、頭の目印を詰めた値</param>
        /// <param name="p_位置の種類の下限">相手とみるのに要る、組の位置の種類の下限</param>
        /// <returns>端の組 (端の番号の順) と、挿入長の幅の下と上</returns>
        internal static (List<候補> A_候補群, int A_下, int A_上) Get_候補群(List<string> p_長い群, Dictionary<ulong, 置き場所> p_目印, List<(ulong A_順, ulong A_逆)> p_頭の対群, int p_位置の種類の下限 = C_位置の種類の下限)
        {
            SortedDictionary<int, int> l_挿入長 = [];
            Dictionary<(int A_端1, int A_端2), List<(int A_長さ1, int A_長さ2)>> l_渡り = [];
            foreach (var (l_順の値, l_逆の値) in p_頭の対群)
            {
                if (!p_目印.TryGetValue(l_順の値, out var l_場所1) || !p_目印.TryGetValue(l_逆の値, out var l_場所2))
                {
                    continue;
                }

                var (l_端1, l_長さ1) = Get_先の端(l_場所1, p_長い群);
                var (l_端2, l_長さ2) = Get_先の端(l_場所2, p_長い群);
                // 同じ配列の上で向かい合う組は挿入長に数える。背を向ける組は、同じ配列の両端を結ぶ渡りに数える
                if ((l_端1 ^ 1) == l_端2 && l_長さ1 + l_長さ2 >= p_長い群[l_端1 >> 1].Length + C_目印の長さ)
                {
                    var l_長さ = l_長さ1 + l_長さ2 - p_長い群[l_端1 >> 1].Length;
                    l_挿入長[l_長さ] = l_挿入長.GetValueOrDefault(l_長さ) + 1;
                    continue;
                }

                if (l_端1 == l_端2)
                {
                    continue;
                }

                if (l_端1 > l_端2)
                {
                    (l_端1, l_長さ1, l_端2, l_長さ2) = (l_端2, l_長さ2, l_端1, l_長さ1);
                }

                if (!l_渡り.TryGetValue((l_端1, l_端2), out var l_一覧))
                {
                    l_一覧 = [];
                    l_渡り[(l_端1, l_端2)] = l_一覧;
                }

                l_一覧.Add((l_長さ1, l_長さ2));
            }

            var l_総数 = l_挿入長.Values.Sum();
            if (l_総数 < C_挿入長を見る組の下限)
            {
                return ([], 0, 0);
            }

            var (l_下, l_上) = (Get_分位(C_挿入長の幅の端), Get_分位(1D - C_挿入長の幅の端));
            Dictionary<int, Dictionary<int, int>> l_端ごとの数 = [];
            foreach (var (l_鍵, l_一覧) in l_渡り)
            {
                _ = l_一覧.RemoveAll(x => x.A_長さ1 + x.A_長さ2 > l_上 + C_挿入長の余裕);
                foreach (var (l_端, l_先) in new[] { (l_鍵.A_端1, l_鍵.A_端2), (l_鍵.A_端2, l_鍵.A_端1), })
                {
                    if (!l_端ごとの数.TryGetValue(l_端, out var l_先ごとの数))
                    {
                        l_先ごとの数 = [];
                        l_端ごとの数[l_端] = l_先ごとの数;
                    }

                    l_先ごとの数[l_先] = l_一覧.Count;
                }
            }

            var l_候補群 = l_渡り.Where(x => (x.Key.A_端1 >> 1) != (x.Key.A_端2 >> 1)
                    && x.Value.Count >= C_組の下限
                    && x.Value.Distinct().Count() >= p_位置の種類の下限
                    && x.Value.Count >= C_相手の割合 * Math.Max(Get_渡る数(x.Key.A_端1, x.Key.A_端2), Get_渡る数(x.Key.A_端2, x.Key.A_端1)))
                .OrderBy(static x => x.Key)
                .Select(static x => new 候補(x.Key.A_端1, x.Key.A_端2, x.Value.Count, x.Value.Select(static y => y.A_長さ1 + y.A_長さ2).Order().ElementAt(x.Value.Count / 2)))
                .ToList();
            return (l_候補群, l_下, l_上);

            // 端から渡る組の数。相手の配列が断片より短く、その反対の端とも結ばれている先へ渡る組は、相手を飛び越しただけなので数えない。
            // 同じ配列の反対の端へ渡る組は、その配列が縦に並ぶ写しもあることを示すだけなので、相手への組よりずっと少なければ数えない
            int Get_渡る数(int p_端, int p_相手)
            {
                var l_反対 = p_長い群[p_相手 >> 1].Length <= l_上 ? l_端ごとの数.GetValueOrDefault(p_相手 ^ 1) : null;
                var l_相手の数 = l_端ごとの数[p_端][p_相手];
                return l_端ごとの数[p_端].Where(x => x.Key == p_相手 || (x.Key == (p_端 ^ 1) ? l_相手の数 < C_自分の両端に対する倍率 * x.Value : l_反対 is null || l_反対.GetValueOrDefault(x.Key) < C_組の下限)).Sum(static x => x.Value);
            }

            int Get_分位(double p_割合)
            {
                var l_数 = 0;
                foreach (var (l_長さ, l_回数) in l_挿入長)
                {
                    l_数 += l_回数;
                    if (l_数 >= p_割合 * l_総数)
                    {
                        return l_長さ;
                    }
                }

                return l_挿入長.Keys.Last();
            }
        }

        /// <summary>
        /// 端の組を、k-1 塩基の重なりで続く短い unitig の道で埋める
        /// </summary>
        /// <param name="p_候補群">端の組 (道が 1 本なら間の配列を書き込む)</param>
        /// <param name="p_端群">端が末尾になる向きの配列</param>
        /// <param name="p_始まり">始まりの k-1 塩基 → その向きの unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_上限">足す長さの上限 (挿入長の幅の上)</param>
        /// <returns>道が 1 本もなかった端の組と、道が割れて決まらなかった端の組</returns>
        private static (List<候補> A_道なし, List<候補> A_割れた群) V_決める_グラフの道(List<候補> p_候補群, List<string> p_端群, Dictionary<string, List<string>> p_始まり, int p_k長, int p_上限)
        {
            List<候補> l_道なし = [];
            List<候補> l_割れた群 = [];
            foreach (var l_候補 in p_候補群)
            {
                var (l_前, l_後) = (p_端群[l_候補.A_端1], p_端群[l_候補.A_端2 ^ 1]);
                var (l_道, l_Is着く) = Get_ただ1つの道(l_前, l_後, Get_次, x => Get_次(Util.V_逆相補(x)).Select(Util.V_逆相補), x => x.Length - (p_k長 - 1), p_上限);
                if (!l_Is着く)
                {
                    l_道なし.Add(l_候補);
                    continue;
                }

                if (l_道 is null)
                {
                    l_割れた群.Add(l_候補);
                    continue;
                }

                // 長い配列を通るただ 1 つの道なら、その配列との組で繋ぐ (対は、間の長い配列を飛び越しただけ)
                if ( l_道.All(x => x.Length < SpanningReadJoiner.C_長さの倍数 * p_k長))
                {
                    l_候補.A_間 = string.Concat(l_道.Select(x => x[(p_k長 - 1)..]));
                    l_候補.A_重なり = p_k長 - 1;
                    l_候補.A_Isグラフの道 = true;
                }
            }

            return (l_道なし, l_割れた群);

            // 長い配列を通る道も数える (除くと、それを飛び越す道がただ 1 つに見える)
            IEnumerable<string> Get_次(string p_配列)
            {
                return p_始まり.TryGetValue(p_配列[^(p_k長 - 1)..], out var l_一覧) ? l_一覧 : [];
            }
        }

        /// <summary>
        /// 道が割れた端の組を、k より長い k-mer がすべてリードに出る道がただ 1 本なら、その道で埋める
        /// </summary>
        /// <remarks>
        /// 短い反復が続く所では、k-mer のグラフに、リードには実在しない組み合わせの道ができる。長い k-mer で見ると、実在しない道には必ずリードにない所がある。
        /// 支えの多いほうを選ぶのではなく、実在しない道を除いて 1 本だけ残るときに決める。少数派の道もリードにあれば、2 本残るので決めない。
        /// </remarks>
        /// <param name="p_候補群">端の組 (道が決まれば間の配列を書き込む)</param>
        /// <param name="p_端群">端が末尾になる向きの配列</param>
        /// <param name="p_始まり">始まりの k-1 塩基 → その向きの unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_上">挿入長の幅の上</param>
        /// <param name="p_組の列">リード対を読み直す手段</param>
        /// <param name="p_控え">前の周までに決まらなかった所 (ここに足す)</param>
        private static void V_決める_長いkmerの道(List<候補> p_候補群, List<string> p_端群, Dictionary<string, List<string>> p_始まり, int p_k長, int p_上, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_組の列, 控え p_控え)
        {
            List<(候補 A_候補, string A_前, string A_後, List<string> A_道群)> l_割れた所 = [];
            foreach (var l_候補 in p_候補群)
            {
                var (l_前, l_後) = (p_端群[l_候補.A_端1], p_端群[l_候補.A_端2 ^ 1]);
                if (!p_控え.A_割れたままの所.Contains(Get_鍵(l_前, l_後)) && Get_道群(l_候補, l_前, l_後) is { Count: > 0 } l_道群)
                {
                    l_割れた所.Add((l_候補, l_前, l_後, l_道群));
                }
            }

            if (l_割れた所.Count == 0)
            {
                return;
            }

            var l_長さ群 = p_組の列().Take(C_長さを見る組の数).SelectMany(static x => new[] { x.A_順リード.Length, x.A_逆リード.Length, }).Where(static x => x > 0).Order().ToList();
            var l_長いkの上限 = l_長さ群.Count == 0 ? 0 : (int)(C_長いkの上限の割合 * l_長さ群[l_長さ群.Count / 2]);
            var l_選んだ道群 = l_割れた所.Select(static _ => new HashSet<string>(StringComparer.Ordinal)).ToList();
            for (var l_長いk = p_k長 + C_長いkの始め; l_長いk <= l_長いkの上限; l_長いk += C_長いkの刻み)
            {
                var l_見る群 = Enumerable.Range(0, l_割れた所.Count).Where(x => l_割れた所[x].A_前.Length >= l_長いk && l_割れた所[x].A_後.Length >= l_長いk).ToList();
                var l_配列群 = l_見る群.Select(x => l_割れた所[x].A_道群.Select(y => l_割れた所[x].A_前[^l_長いk..] + y + l_割れた所[x].A_後[(p_k長 - 1)..l_長いk]).ToList()).ToList();
                if (l_見る群.Count == 0)
                {
                    break;
                }

                var (l_番号, l_順の回数, l_逆の回数) = KmerOccurrenceCounter.Get_回数(l_配列群.SelectMany(static x => x), l_長いk, p_組の列().Take(C_読む組の上限).SelectMany(static x => new[] { x.A_順リード, x.A_逆リード, }), Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数));
                for (var l_番 = 0; l_番 < l_見る群.Count; l_番++)
                {
                    var l_支え群 = l_配列群[l_番].Select(x => Enumerable.Range(0, x.Length - l_長いk + 1).Min(y => l_番号[UnitigBuilder.Get_正規向き(x.Substring(y, l_長いk))] is var z ? l_順の回数[z] + l_逆の回数[z] : 0L)).ToList();
                    var l_一番 = l_支え群.IndexOf(l_支え群.Max());
                    var l_二番の支え = l_支え群.Where((_, i) => i != l_一番).DefaultIfEmpty(0L).Max();
                    if (l_支え群[l_一番] >= C_道の支えの下限 && l_二番の支え <= C_実在しない道の割合 * l_支え群[l_一番])
                    {
                        _ = l_選んだ道群[l_見る群[l_番]].Add(l_割れた所[l_見る群[l_番]].A_道群[l_一番]);
                    }
                }
            }

            for (var l_番 = 0; l_番 < l_割れた所.Count; l_番++)
            {
                var (l_候補, l_前, l_後, _) = l_割れた所[l_番];
                // 長さによって違う道を指すなら決めない
                if (l_選んだ道群[l_番].Count != 1)
                {
                    _ = p_控え.A_割れたままの所.Add(Get_鍵(l_前, l_後));
                    continue;
                }

                l_候補.A_間 = l_選んだ道群[l_番].Single();
                l_候補.A_重なり = p_k長 - 1;
                l_候補.A_Is長いkmerの道 = true;
            }

            (string A_始め, string A_終わり) Get_鍵(string p_前, string p_後)
            {
                return (p_前[^p_k長..], p_後[..p_k長]);
            }

            // 挿入長に収まる道の、間の配列をすべて並べる。多すぎるか、長い配列を通る道があれば空。
            // 短すぎる道も並べる (リードに実在するなら、隣どうしの続き方が 1 つに決まっていない)。選んだ道の長さは、呼び手が挿入長の幅と比べる
            List<string> Get_道群(候補 p_候補, string p_前, string p_後)
            {
                HashSet<string> l_道群 = new(StringComparer.Ordinal);
                Stack<(string A_今, string A_間, bool A_Is長い配列を通る)> l_待ち = [];
                l_待ち.Push((p_前, string.Empty, false));
                var l_歩数 = 0;
                while (l_待ち.TryPop(out var l_所))
                {
                    if (++l_歩数 > C_並べる歩数の上限 || l_道群.Count > C_並べる道の上限)
                    {
                        return [];
                    }

                    foreach (var l_次 in p_始まり.TryGetValue(l_所.A_今[^(p_k長 - 1)..], out var l_一覧) ? l_一覧 : [])
                    {
                        var l_Is着く = string.Equals(l_次, p_後, StringComparison.Ordinal);
                        var l_間 = l_Is着く ? l_所.A_間 : l_所.A_間 + l_次[(p_k長 - 1)..];
                        var l_長さ = p_候補.A_長さの和 + l_間.Length - (p_k長 - 1);
                        if (l_長さ > p_上 + C_挿入長の余裕)
                        {
                            continue;
                        }

                        if (!l_Is着く)
                        {
                            l_待ち.Push((l_次, l_間, l_所.A_Is長い配列を通る || l_次.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長));
                        }
                        else if (l_所.A_Is長い配列を通る)
                        {
                            return [];
                        }
                        else
                        {
                            _ = l_道群.Add(l_間);
                        }
                    }
                }

                return [.. l_道群.Order(StringComparer.Ordinal)];
            }
        }

        /// <summary>
        /// グラフに道のない端の組を、両端の近くに乗る対のリードだけで数えた k-mer の道で埋める
        /// </summary>
        /// <param name="p_全候補群">端の組 (道が 1 本なら間の配列を書き込む)</param>
        /// <param name="p_端群">端が末尾になる向きの配列</param>
        /// <param name="p_長い群">長い unitig</param>
        /// <param name="p_目印">目印の表</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_上限">足す長さの上限 (挿入長の幅の上)</param>
        /// <param name="p_組の列">リード対を読み直す手段</param>
        /// <param name="p_控え">前の周までに決まらなかった所 (ここに足す)</param>
        private static void V_決める_近くのリードの道(List<候補> p_全候補群, List<string> p_端群, List<string> p_長い群, Dictionary<ulong, 置き場所> p_目印, int p_k長, int p_上限, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_組の列, 控え p_控え)
        {
            var l_候補群 = p_全候補群.Where(x => !p_控え.A_決まらない所.Contains(Get_端のkmer(x))).ToList();
            if (l_候補群.Count == 0)
            {
                return;
            }

            Dictionary<int, int> l_端の候補 = [];
            for (var l_番 = 0; l_番 < l_候補群.Count; l_番++)
            {
                l_端の候補[l_候補群[l_番].A_端1] = l_番;
                l_端の候補[l_候補群[l_番].A_端2] = l_番;
            }

            var l_リード群 = l_候補群.Select(static _ => new List<string>()).ToList();
            foreach (var (l_順リード, l_逆リード) in p_組の列().Take(C_読む組の上限))
            {
                var l_番1 = Get_候補の番(l_順リード);
                var l_番2 = Get_候補の番(l_逆リード);
                foreach (var l_番 in new[] { l_番1, l_番2 == l_番1 ? null : l_番2, }.OfType<int>())
                {
                    if (l_リード群[l_番].Count < 2 * C_集める組の上限)
                    {
                        l_リード群[l_番].Add(l_順リード);
                        l_リード群[l_番].Add(l_逆リード);
                    }
                }
            }

            _ = Parallel.For(0, l_候補群.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_番 =>
            {
                var l_候補 = l_候補群[l_番];
                Dictionary<string, int> l_数 = new(StringComparer.Ordinal);
                foreach (var l_リード in l_リード群[l_番].SelectMany(static x => x.Split('N')))
                {
                    for (var l_位置 = 0; l_位置 + p_k長 <= l_リード.Length; l_位置++)
                    {
                        var l_kmer = UnitigBuilder.Get_正規向き(l_リード.Substring(l_位置, p_k長));
                        l_数[l_kmer] = l_数.GetValueOrDefault(l_kmer) + 1;
                    }
                }

                var (l_始め, l_終わり) = Get_端のkmer(l_候補);
                // 最も太い道の、いちばん浅い k-mer の数を求める (下限を上げていって、着かなくなる手前)
                var l_下限 = C_近くのkmerの下限;
                var (l_着く, l_着かない) = (0, l_数.Values.DefaultIfEmpty(0).Max() + 1);
                while (l_着かない - l_着く > 1)
                {
                    l_下限 = (l_着く + l_着かない) / 2;
                    (l_着く, l_着かない) = Get_ただ1つの道(l_始め, l_終わり, x => Get_隣(x[1..], true), x => Get_隣(x[..^1], false), static _ => 1, p_上限).A_Is着く ? (l_下限, l_着かない) : (l_着く, l_下限);
                }

                l_下限 = Math.Max(C_近くのkmerの下限, (int)Math.Ceiling(C_太い道との比 * l_着く));
                var (l_道, _) = Get_ただ1つの道(l_始め, l_終わり, x => Get_隣(x[1..], true), x => Get_隣(x[..^1], false), static _ => 1, p_上限);
                if (l_道 is not null)
                {
                    // 道の k-mer は 1 塩基ずつ進む。最後の 1 塩基は相手の最初の k-mer の末尾なので、相手の配列は k 塩基目の次から足す
                    l_候補.A_間 = string.Concat(l_道.Append(l_終わり).Select(static x => x[^1]));
                    l_候補.A_重なり = p_k長;
                }

                IEnumerable<string> Get_隣(string p_共通, bool p_Is後ろ)
                {
                    foreach (var l_塩基 in "ACGT")
                    {
                        var l_kmer = p_Is後ろ ? p_共通 + l_塩基 : l_塩基 + p_共通;
                        if (l_kmer == (p_Is後ろ ? l_終わり : l_始め) || l_数.GetValueOrDefault(UnitigBuilder.Get_正規向き(l_kmer)) >= l_下限)
                        {
                            yield return l_kmer;
                        }
                    }
                }
            });

            p_控え.A_決まらない所.UnionWith(l_候補群.Where(static x => x.A_間 is null).Select(Get_端のkmer));

            (string A_始め, string A_終わり) Get_端のkmer(候補 p_候補)
            {
                return (p_端群[p_候補.A_端1][^p_k長..], p_端群[p_候補.A_端2 ^ 1][..p_k長]);
            }

            int? Get_候補の番(string p_リード)
            {
                return Get_置き場所(p_リード, p_目印) is { } l_場所 && Get_先の端(l_場所, p_長い群) is var (l_端, l_長さ) && l_長さ <= p_上限 + C_挿入長の余裕 && l_端の候補.TryGetValue(l_端, out var l_番) ? l_番 : null;
            }
        }

        /// <summary>
        /// 深さの合わない繋ぎと、輪になる繋ぎと、両隣より深い区間の両側の繋ぎを除く
        /// </summary>
        /// <param name="p_候補群">道の決まった端の組</param>
        /// <param name="p_深さ">unitig の番号 → 深さ</param>
        /// <returns>端の番号 → 繋ぎ (両方の端から引ける)</returns>
        internal static Dictionary<int, 候補> Get_繋ぎ(List<候補> p_候補群, Dictionary<int, double> p_深さ)
        {
            Dictionary<int, 候補> l_相手 = [];
            // 組の多い順に採り、輪になる最後の 1 か所は繋がない
            foreach (var l_候補 in p_候補群.OrderByDescending(static x => x.A_組数).ThenBy(static x => x.A_端1))
            {
                var (l_深さ1, l_深さ2) = (p_深さ[l_候補.A_端1 >> 1], p_深さ[l_候補.A_端2 >> 1]);
                if (Math.Max(l_深さ1, l_深さ2) > C_深さの比の上限 * Math.Min(l_深さ1, l_深さ2) || l_相手.ContainsKey(l_候補.A_端1) || l_相手.ContainsKey(l_候補.A_端2) || Get_反対の端(l_候補.A_端1 ^ 1) == l_候補.A_端2)
                {
                    continue;
                }

                l_相手[l_候補.A_端1] = l_候補;
                l_相手[l_候補.A_端2] = l_候補;
            }

            foreach (var l_始め in l_相手.Keys.Where(x => !l_相手.ContainsKey(x ^ 1)).Order().ToList())
            {
                // 端から並びを辿り、繋ぎごとの前後の深さを見る (並びは両方の端から 2 回辿るが、結果は同じになる)
                List<(int A_番号, 候補? A_次)> l_並び = [];
                for (int? l_端 = l_始め; l_端 is { } l_今の端;)
                {
                    var l_次 = l_相手.GetValueOrDefault(l_今の端);
                    l_並び.Add((l_今の端 >> 1, l_次));
                    l_端 = l_次 is null ? null : (l_次.A_端1 == l_今の端 ? l_次.A_端2 : l_次.A_端1) ^ 1;
                }

                for (var l_左 = 1; l_左 < l_並び.Count - 1; l_左++)
                {
                    var l_最小 = double.MaxValue;
                    for (var l_右 = l_左; l_右 < l_並び.Count - 1; l_右++)
                    {
                        l_最小 = Math.Min(l_最小, p_深さ[l_並び[l_右].A_番号]);
                        if (l_最小 < C_反復とみる深さの比 * Math.Max(p_深さ[l_並び[l_左 - 1].A_番号], p_深さ[l_並び[l_右 + 1].A_番号]))
                        {
                            continue;
                        }

                        foreach (var l_外す in new[] { l_並び[l_左 - 1].A_次, l_並び[l_右].A_次, }.OfType<候補>())
                        {
                            _ = l_相手.Remove(l_外す.A_端1);
                            _ = l_相手.Remove(l_外す.A_端2);
                        }
                    }
                }
            }

            return l_相手;

            // 端から、これまでの繋ぎを辿って着く、並びの反対の端
            int Get_反対の端(int p_端)
            {
                var l_端 = p_端;
                while (l_相手.TryGetValue(l_端, out var l_次))
                {
                    l_端 = (l_次.A_端1 == l_端 ? l_次.A_端2 : l_次.A_端1) ^ 1;
                }

                return l_端;
            }
        }

        /// <summary>
        /// 配列の真ん中を切り出す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ">長さの上限</param>
        /// <returns>真ん中の配列 (短ければ全体)</returns>
        internal static string Get_真ん中(string p_配列, int p_長さ)
        {
            return p_配列.Length <= p_長さ ? p_配列 : p_配列.Substring((p_配列.Length - p_長さ) / 2, p_長さ);
        }

        #endregion
    }
}
