using Tsugiki.Commons;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 少数派の株の k-mer が所々だけカットオフを越えてできた、本道の写しの長い行き止まりの枝と、どこにも繋がらない小片を、索引から控えへ移す
    /// </summary>
    /// <remarks>
    /// 割合が 1 割から 2 割ほどの株は、間引いた後の深さの揺れで k-mer の一部だけがカットオフを越える。
    /// 違いが近くに 2 つ以上あると、その k-mer は本道から分かれて 2k-1 塩基より長く延びてから途切れ、先端を刈る規則 (2k-1 塩基まで、置換で並べて違い 2 つまで) にかからない。
    /// 挿入・欠失を含む株の枝は、短くても置換で並べると違いが多く見えて残る。
    /// 枝が残った所で本体が切れ、違いの間の k-mer だけが残った所はどこにも繋がらない小片として書き出される。
    /// そこで、次をすべて満たす枝と小片を、刈った枝と同じく控えへ移す (少数側の道は後で元のリードから拾い直す)。多数側を通す書き方のときだけ使う。
    /// - 枝: 片方の端が行き止まりで、もう片方が本道に繋がり、本道が枝より先まで続く。小片: どちらの端も繋がらず、ほかの unitig の中に同じ長さで並ぶ所がある
    /// - 本道の写しで、置換と挿入・欠失 (長さによらず 1 つと数える) の数が 1 つ以上、延びの C_違いの間隔 塩基ごとに 1 つまで (ずれは C_ずれの上限 塩基まで)
    /// - 元のリードで数えた割合が、多数側を通す泡の上限 (TipClipper.C_通す割合の上限) 以下
    /// </remarks>
    internal static class MinorFragmentTrimmer
    {
        #region 定数

        /// <summary>
        /// 本道の写しとみる違いの密度 (延びのこの塩基数ごとに 1 つまで。準種や少数派の株の違いより粗い別の配列は残す)
        /// </summary>
        public const int C_違いの間隔 = 20;

        /// <summary>
        /// 断片と本道を並べるときに吸収する、挿入・欠失のずれの上限 (塩基)
        /// </summary>
        public const int C_ずれの上限 = 6;

        /// <summary>
        /// 見る枝と小片の長さの上限 (k の倍率)
        /// </summary>
        public const int C_長さの倍率 = 8;

        /// <summary>
        /// 小片を本道に並べるときの種の長さ
        /// </summary>
        public const int C_種の長さ = 15;

        /// <summary>
        /// 小片を本道に並べるのに要る、同じ並びに乗る種の数の下限
        /// </summary>
        public const int C_種の最少数 = 3;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 少数派の株の長い枝と小片を索引から控えへ移す
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (移したら変わる)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <returns>移した枝と小片の数 (枝, 小片)</returns>
        public static (int A_枝, int A_小片) V_控えへ移す(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計)
        {
            var l_候補 = Get_候補(p_unitig群, p_索引.A_k長, p_索引);
            if (l_候補.Count == 0)
            {
                return (0, 0);
            }

            var l_深さ群 = p_深さ計.Get_深さ群([.. l_候補.SelectMany(static x => new[] { x.A_断片, x.A_本道, })]);
            var (l_枝の数, l_小片の数) = (0, 0);
            HashSet<string> l_移した = new(StringComparer.Ordinal);
            for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
            {
                var (l_断片の深さ, l_本道の深さ) = (l_深さ群[2 * l_番], l_深さ群[(2 * l_番) + 1]);
                if (l_断片の深さ.A_合計 >= l_本道の深さ.A_合計 || BubblePopper.Get_割合(l_断片の深さ, l_本道の深さ) > TipClipper.C_通す割合の上限)
                {
                    continue;
                }

                if (!l_移した.Add(UnitigBuilder.Get_正規向き(l_候補[l_番].A_断片)))
                {
                    continue;
                }

                TipClipper.V_除去_枝(p_索引, l_候補[l_番].A_断片);
                if (l_候補[l_番].A_Is小片)
                {
                    l_小片の数++;
                }
                else
                {
                    l_枝の数++;
                }
            }

            return (l_枝の数, l_小片の数);
        }

        /// <summary>
        /// 形と配列の合う枝と小片を、比べる本道の同じ長さの所と組にして集める (深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>断片 (枝は分岐点から行き止まりへ向けた向き) と本道の組</returns>
        internal static List<(string A_断片, string A_本道, bool A_Is小片)> Get_候補(IReadOnlyList<string> p_unitig群, int p_k長, TrustedKmerIndex p_索引)
        {
            var l_上限長 = C_長さの倍率 * p_k長;
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, p_k長);
            List<(string, string, bool)> l_結果 = [];
            List<string> l_小片群 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > l_上限長 || CircularGenomeResolver.Is環に閉じる(l_unitig, p_k長))
                {
                    continue;
                }

                var l_前 = TipClipper.Get_続き(l_始まり, Util.V_逆相補(l_unitig), p_k長).Count > 0;
                var l_後 = TipClipper.Get_続き(l_始まり, l_unitig, p_k長).Count > 0;
                if (!l_前 && !l_後)
                {
                    l_小片群.Add(l_unitig);
                    continue;
                }

                // 2k-1 塩基までの枝は先端を刈る規則が先に見ている (残っているのは、挿入・欠失で並びがずれて違いが多く見えたもの)
                if (l_前 == l_後)
                {
                    continue;
                }

                var l_枝 = l_前 ? l_unitig : Util.V_逆相補(l_unitig);
                if (TipClipper.Get_最も深い道(l_始まり, l_枝, p_索引) is not { } l_道 || !TipClipper.Is先まで続く(l_始まり, l_道, l_枝.Length + 1, p_k長))
                {
                    continue;
                }

                // 本道は枝より C_ずれの上限 塩基長く延ばし、枝の先の挿入・欠失のずれを並べて吸収する (本道の終わりは自由)
                var l_延ばした道 = TipClipper.Get_延ばした道(l_始まり, l_道, l_枝.Length + C_ずれの上限, p_k長);
                if (l_延ばした道.Length >= l_枝.Length && Get_写しの所(l_枝[(p_k長 - 1)..], l_延ばした道[(p_k長 - 1)..], p_Is頭も自由: false) is { } l_所)
                {
                    l_結果.Add((l_枝, l_延ばした道[..(p_k長 - 1 + l_所.A_終わり)], false));
                }
            }

            if (l_小片群.Count > 0)
            {
                l_結果.AddRange(Get_小片の候補(p_unitig群, l_小片群, p_k長));
            }

            return l_結果;
        }

        /// <summary>
        /// 断片を本道の窓に並べ、本道の写しなら、並んだ本道の範囲を返す
        /// </summary>
        /// <remarks>
        /// 断片は丸ごと、本道の窓は頭 (指定したとき) と終わりを自由にして、置換と挿入・欠失の数が最も少ない並べ方を探す。
        /// 違いの数が 1 つ以上で、断片の C_違いの間隔 塩基ごとに 1 つまでなら写しとみる (挿入・欠失は長さによらず 1 つと数える)。
        /// </remarks>
        /// <param name="p_断片">断片 (分岐点の後の所)</param>
        /// <param name="p_窓">本道の窓 (断片より長くてよい)</param>
        /// <param name="p_Is頭も自由">本道の窓の頭を飛ばしてよいか (偽なら窓の頭から並べる)</param>
        /// <returns>並んだ本道の範囲、写しでなければ null</returns>
        public static (int A_始まり, int A_終わり)? Get_写しの所(string p_断片, string p_窓, bool p_Is頭も自由)
        {
            var (l_縦, l_横) = (p_断片.Length, p_窓.Length);
            var l_上限 = Math.Max(1, p_断片.Length / C_違いの間隔);
            if (l_縦 == 0 || l_横 == 0)
            {
                return null;
            }

            // 状態 (並ぶ、断片だけ r 塩基進んだ挿入、窓だけ r 塩基進んだ欠失。r は 1 から C_ずれの上限) ごとに、違いの数と並びの始まりを行ごとに持つ。
            // 置換は 1 つ、挿入・欠失は長さによらず 1 つと数える (長さは C_ずれの上限 まで)
            const int l_無い = int.MaxValue / 4;
            const int l_ずれ = C_ずれの上限;
            var l_状態数 = 1 + (2 * l_ずれ);
            var l_前 = new (int A_数, int A_始まり)[l_状態数, l_横 + 1];
            var l_今 = new (int A_数, int A_始まり)[l_状態数, l_横 + 1];
            for (var j = 0; j <= l_横; j++)
            {
                l_前[0, j] = p_Is頭も自由 || j == 0 ? (0, p_Is頭も自由 ? j : 0) : (l_無い, 0);
                for (var r = 1; r <= l_ずれ; r++)
                {
                    l_前[r, j] = (l_無い, 0);
                    l_前[l_ずれ + r, j] = !p_Is頭も自由 && j == r ? (1, 0) : (l_無い, 0);
                }
            }

            for (var i = 1; i <= l_縦; i++)
            {
                var l_行の最小 = l_無い;
                for (var j = 0; j <= l_横; j++)
                {
                    // 並ぶ: 斜めの前のどの状態からでも
                    var l_並ぶ = (l_無い, 0);
                    if (j > 0)
                    {
                        var l_置換 = p_断片[i - 1] == p_窓[j - 1] ? 0 : 1;
                        for (var r = 0; r < l_状態数; r++)
                        {
                            l_並ぶ = Get_小さい方(l_並ぶ, Get_足す(l_前[r, j - 1], l_置換));
                        }
                    }

                    l_今[0, j] = l_並ぶ;

                    // 挿入: 上の、並ぶか欠失の状態から開き、挿入の状態は 1 塩基ずつ延ばす
                    var l_開く = l_前[0, j];
                    for (var r = 1; r <= l_ずれ; r++)
                    {
                        l_開く = Get_小さい方(l_開く, l_前[l_ずれ + r, j]);
                    }

                    l_今[1, j] = Get_足す(l_開く, 1);
                    for (var r = 2; r <= l_ずれ; r++)
                    {
                        l_今[r, j] = l_前[r - 1, j];
                    }

                    // 欠失: 左の、並ぶか挿入の状態から開き、欠失の状態は 1 塩基ずつ延ばす
                    if (j > 0)
                    {
                        var l_左 = l_今[0, j - 1];
                        for (var r = 1; r <= l_ずれ; r++)
                        {
                            l_左 = Get_小さい方(l_左, l_今[r, j - 1]);
                        }

                        l_今[l_ずれ + 1, j] = Get_足す(l_左, 1);
                        for (var r = 2; r <= l_ずれ; r++)
                        {
                            l_今[l_ずれ + r, j] = l_今[l_ずれ + r - 1, j - 1];
                        }
                    }
                    else
                    {
                        for (var r = 1; r <= l_ずれ; r++)
                        {
                            l_今[l_ずれ + r, j] = (l_無い, 0);
                        }
                    }

                    for (var r = 0; r < l_状態数; r++)
                    {
                        l_行の最小 = Math.Min(l_行の最小, l_今[r, j].A_数);
                    }
                }

                if (l_行の最小 > l_上限)
                {
                    return null;
                }

                (l_前, l_今) = (l_今, l_前);
            }

            // 窓の終わりは自由 (窓だけ進む欠失で終えるのは、窓をそこで終えるのと同じなので、並ぶか挿入で終える所を見る)。
            // 違いの最も少ない所 (同じなら断片の長さに近い所) で終える
            var (l_最良, l_終わり, l_始まり) = (l_無い, -1, 0);
            for (var j = 0; j <= l_横; j++)
            {
                var l_候 = l_前[0, j];
                for (var r = 1; r <= l_ずれ; r++)
                {
                    l_候 = Get_小さい方(l_候, l_前[r, j]);
                }

                if (l_候.A_数 < l_最良 || (l_候.A_数 == l_最良 && Math.Abs(j - l_候.A_始まり - l_縦) < Math.Abs(l_終わり - l_始まり - l_縦)))
                {
                    (l_最良, l_終わり, l_始まり) = (l_候.A_数, j, l_候.A_始まり);
                }
            }

            return l_最良 >= 1 && l_最良 <= l_上限 ? (l_始まり, l_終わり) : null;
        }

        /// <summary>
        /// 並べたここまでの違いの数に足す (並べられない所は並べられないまま)
        /// </summary>
        /// <param name="p_値">違いの数と並びの始まり</param>
        /// <param name="p_足す数">足す数</param>
        /// <returns>足した値</returns>
        private static (int A_数, int A_始まり) Get_足す((int A_数, int A_始まり) p_値, int p_足す数)
        {
            return (p_値.A_数 + p_足す数, p_値.A_始まり);
        }

        /// <summary>
        /// 違いの少ないほう (同じなら前に渡したほう)
        /// </summary>
        /// <param name="p_値1">違いの数と並びの始まり</param>
        /// <param name="p_値2">もう 1 つ</param>
        /// <returns>少ないほう</returns>
        private static (int A_数, int A_始まり) Get_小さい方((int A_数, int A_始まり) p_値1, (int A_数, int A_始まり) p_値2)
        {
            return p_値2.A_数 < p_値1.A_数 ? p_値2 : p_値1;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// どこにも繋がらない小片を、ほかの unitig の中の同じ長さの所に並べ、本道の写しになるものを集める
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_小片群">小片</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>小片と本道の組</returns>
        private static List<(string A_断片, string A_本道, bool A_Is小片)> Get_小片の候補(IReadOnlyList<string> p_unitig群, List<string> p_小片群, int p_k長)
        {
            var l_最短 = p_小片群.Min(static x => x.Length);
            var l_本道群 = p_unitig群.Where(x => x.Length >= Math.Max(2 * p_k長, l_最短)).ToList();
            HashSet<string> l_小片の集合 = new(p_小片群, StringComparer.Ordinal);
            Dictionary<ulong, List<(int A_本道, int A_位置)>> l_種の表 = new(KmerComparer.S_共通);
            for (var l_番 = 0; l_番 < l_本道群.Count; l_番++)
            {
                if (l_小片の集合.Contains(l_本道群[l_番]))
                {
                    continue;
                }

                foreach (var (l_鍵, l_位置) in Get_種群(l_本道群[l_番]))
                {
                    if (!l_種の表.TryGetValue(l_鍵, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_種の表[l_鍵] = l_一覧;
                    }

                    l_一覧.Add((l_番, l_位置));
                }
            }

            List<(string, string, bool)> l_結果 = [];
            foreach (var l_小片 in p_小片群)
            {
                foreach (var l_向き in new[] { l_小片, Util.V_逆相補(l_小片), })
                {
                    // 種ごとに (本道, 本道の位置 - 小片の位置) へ票を入れ、最も多い並びを取る
                    Dictionary<(int, int), int> l_票 = [];
                    foreach (var (l_鍵, l_位置) in Get_種群(l_向き))
                    {
                        if (!l_種の表.TryGetValue(l_鍵, out var l_一覧) || l_一覧.Count > 4)
                        {
                            continue;
                        }

                        foreach (var (l_本道の番, l_本道の位置) in l_一覧)
                        {
                            var l_並び = (l_本道の番, l_本道の位置 - l_位置);
                            l_票[l_並び] = l_票.GetValueOrDefault(l_並び) + 1;
                        }
                    }

                    if (l_票.Count == 0)
                    {
                        continue;
                    }

                    var l_最良 = l_票.OrderByDescending(static x => x.Value).ThenBy(static x => x.Key.Item1).ThenBy(static x => x.Key.Item2).First();
                    var (l_番, l_ずれ) = l_最良.Key;
                    if (l_最良.Value < C_種の最少数 || l_ずれ < 0 || l_ずれ + l_向き.Length > l_本道群[l_番].Length)
                    {
                        continue;
                    }

                    // 種の並びの前後に C_ずれの上限 塩基ずつ広げた本道の窓に、小片を丸ごと並べる (挿入・欠失のずれを吸収する)
                    var l_窓の始まり = Math.Max(0, l_ずれ - C_ずれの上限);
                    var l_窓 = l_本道群[l_番][l_窓の始まり..Math.Min(l_本道群[l_番].Length, l_ずれ + l_向き.Length + C_ずれの上限)];
                    if (Get_写しの所(l_向き, l_窓, p_Is頭も自由: true) is { } l_所)
                    {
                        l_結果.Add((l_向き, l_窓[l_所.A_始まり..l_所.A_終わり], true));
                    }

                    break;
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 配列の C_種の長さ 塩基の種 (A/C/G/T だけのもの) を、2 ビットずつ詰めた鍵と位置で返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>鍵と位置</returns>
        private static IEnumerable<(ulong A_鍵, int A_位置)> Get_種群(string p_配列)
        {
            var l_鍵 = 0UL;
            var l_有効 = 0;
            var l_覆い = (1UL << (2 * C_種の長さ)) - 1UL;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_値 = p_配列[l_位置] switch
                {
                    'A' => 0UL,
                    'C' => 1UL,
                    'G' => 2UL,
                    'T' => 3UL,
                    _ => ulong.MaxValue,
                };
                if (l_値 == ulong.MaxValue)
                {
                    l_有効 = 0;
                    continue;
                }

                l_鍵 = ((l_鍵 << 2) | l_値) & l_覆い;
                if (++l_有効 >= C_種の長さ)
                {
                    yield return (l_鍵, l_位置 - C_種の長さ + 1);
                }
            }
        }

        #endregion
    }
}
