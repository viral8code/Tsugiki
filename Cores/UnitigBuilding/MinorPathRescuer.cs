using System.Collections.Concurrent;
using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 組み上げに使う索引のカットオフより浅くて落ちた少数側の道 (1 塩基の置換、1 塩基の挿入・欠失) を、元のリードで確かめて拾い直す
    /// </summary>
    /// <remarks>
    /// 深いデータは間引いた後の深さ (既定 100 倍) でカットオフを決めるので、1 割ほどの準種や少数派の変異の k-mer はカットオフに届かず、泡になる前に消える。
    /// そこで、カットオフ未満でも 2 回以上出た k-mer を控えておき、unitig の途中から 1 塩基違いで分かれる控えの k-mer を見つけたら、
    /// 本道の配列から少数側の道 (置換・挿入・欠失のどれか、控えに最もよく出るもの) を組み立てる。
    /// 少数側の道は本道の配列から作るので、近くの配列の逆向きの写しへ折り返す枝や、離れた所へ飛ぶ道は作らない。
    /// その道と本道を元のリードで鎖ごとに数え、泡と同じ見分け方 (BubblePopper.Get_判定、鎖の偏りは割合で見る) で本物の違いとみたものだけを、
    /// 多数側を通した少数側 (variant=minor rescued=true) として返す。
    /// 索引にも unitig にも戻さない (本道はもとから通っているので、配列も繋がりも変わらない)。多数側を通す書き方のときだけ使う。
    /// 道の窓が unitig の端や分岐にかかる所、k 以内に 2 つの違いがある所 (控えに出る割合が足りない) は拾わない。
    /// </remarks>
    internal static class MinorPathRescuer
    {
        #region 定数

        /// <summary>
        /// カットオフ未満でも控えておく出現回数の下限 (1 回だけの k-mer は読み誤りが大半で数も多いので控えない)
        /// </summary>
        public const ulong C_控えの下限 = 2UL;

        /// <summary>
        /// 少数側の道の k-mer のうち、控えに C_控えの下限 回以上出ているものの割合の下限 (偶々重なった読み誤りの組み立てを、元のリードで数える前に減らす)
        /// </summary>
        public const double C_控えに出る割合の下限 = 0.5D;

        /// <summary>
        /// 組み上げに使う索引の出現回数で見た、少数側の道の中央値の、本道の中央値に対する比の下限 (本物の違いの割合の下限 3% より少し低くして、間引きの揺れで落とさない)
        /// </summary>
        public const double C_索引で見る割合の下限 = 0.015D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// カットオフ未満で落ちた少数側の道を拾い直し、多数側を通した本物の違いとして返す (索引も unitig も変えない)
        /// </summary>
        /// <param name="p_unitig群">多数側を通した後の unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (カットオフ未満の k-mer を控えていること)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_除くkmer">少数側の道がこの k-mer (正規向き) を 1 つでも含むなら拾わない (もう残した少数側と同じ違い)</param>
        /// <returns>拾い直した少数側 (多数側を通した泡として、拾い直した印付き)</returns>
        public static List<変異の泡> Get_拾い直した変異(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, IReadOnlySet<string> p_除くkmer)
        {
            if (p_索引.A_控えkmer数 == 0)
            {
                return [];
            }

            var l_k長 = p_索引.A_k長;
            var l_候補 = Get_候補(p_unitig群, p_索引).Where(x => !Enumerable.Range(0, x.A_少数側.Length - l_k長 + 1).Any(i => p_除くkmer.Contains(UnitigBuilder.Get_正規向き(x.A_少数側.Substring(i, l_k長))))).ToList();
            if (l_候補.Count == 0)
            {
                return [];
            }

            var l_深さ群 = p_深さ計.Get_深さ群([.. l_候補.SelectMany(static x => new[] { x.A_本道, x.A_少数側, })]);
            List<変異の泡> l_結果 = [];
            for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
            {
                var l_候 = l_候補[l_番];
                var (l_本道の深さ, l_少数側の深さ) = (l_深さ群[2 * l_番], l_深さ群[(2 * l_番) + 1]);
                // 多数側を通すのは割合が C_通す割合の上限 以下のときだけ (間引きの偏りで多めに見えた違いは、通しで書けないので拾わない)
                if (l_少数側の深さ.A_合計 < l_本道の深さ.A_合計
                    && BubblePopper.Get_割合(l_少数側の深さ, l_本道の深さ) <= TipClipper.C_通す割合の上限
                    && BubblePopper.Get_判定(l_候.A_本道, l_候.A_少数側, l_候.A_種類, l_本道の深さ, l_少数側の深さ, p_Is比で片鎖を見る: true) == 泡の判定.変異)
                {
                    l_結果.Add(new 変異の泡(l_候.A_本道, l_候.A_少数側, l_候.A_種類, l_本道の深さ.A_合計, l_少数側の深さ.A_合計, A_Is通した: true) { A_Is拾い直した = true });
                }
            }

            Logger.V_出力(メッセージID.少数側を拾い直した, l_候補.Count, l_結果.Count);
            foreach (var l_泡 in l_結果)
            {
                Logger.V_出力(メッセージID.少数派を別に残した, l_泡.A_種類, l_泡.A_多数側の道.Length, l_泡.A_少数側の道.Length, l_泡.A_多数側の深さ, l_泡.A_少数側の深さ, l_泡.A_割合 * 100D);
            }

            return l_結果;
        }

        /// <summary>
        /// unitig の中で、控えの k-mer へ 1 塩基違いで分かれる所から、少数側の道の候補を作る (索引は変えない、深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>本道と少数側の道の組 (同じ泡は 1 つにまとめ、鍵の順)</returns>
        internal static List<候補> Get_候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_見つけた = new ConcurrentBag<候補>();
            _ = Parallel.For(0, p_unitig群.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_番 =>
            {
                var l_unitig = p_unitig群[l_番];
                foreach (var l_向き in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    foreach (var l_候 in Get_候補_1本(l_向き, p_索引))
                    {
                        l_見つけた.Add(l_候);
                    }
                }
            });

            // 同じ泡は両方の向きから見つかるので、鍵 (2 本の正規向きの組) でまとめる
            Dictionary<string, 候補> l_まとめ = new(StringComparer.Ordinal);
            foreach (var l_候 in l_見つけた)
            {
                if (!l_まとめ.TryGetValue(l_候.A_鍵, out var l_前) || string.CompareOrdinal(l_候.A_少数側, l_前.A_少数側) < 0)
                {
                    l_まとめ[l_候.A_鍵] = l_候;
                }
            }

            return [.. l_まとめ.OrderBy(static x => x.Key, StringComparer.Ordinal).Select(static x => x.Value)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 本の unitig の 1 つの向きで、分かれ目ごとに少数側の道の候補を作る
        /// </summary>
        /// <param name="p_配列">unitig (の 1 つの向き)</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>候補</returns>
        private static List<候補> Get_候補_1本(string p_配列, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_配列);
            var l_次 = new byte[l_k長];
            List<候補> l_結果 = [];

            // 入口の k-mer は p_配列[l_入口..(l_入口 + k)]、違いは位置 l_入口 + k から。前後に k 塩基以上の本道が要る
            for (var l_入口 = 0; l_入口 + (2 * l_k長) + 1 <= p_配列.Length; l_入口++)
            {
                var l_位置 = l_入口 + l_k長;
                l_塩基列.AsSpan(l_入口 + 1, l_k長 - 1).CopyTo(l_次);
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    if (l_塩基 == l_塩基列[l_位置])
                    {
                        continue;
                    }

                    l_次[^1] = l_塩基;
                    if (p_索引.Get_控えカバレッジ(l_次) < C_控えの下限 || p_索引.Haskmer(l_次))
                    {
                        continue;
                    }

                    if (Get_最もよい道(p_配列, l_入口, Util.Get_塩基文字(l_塩基), p_索引) is { } l_候)
                    {
                        l_結果.Add(l_候);
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 分かれ目の 1 塩基違いから考えられる置換・挿入・欠失の道のうち、控えに最もよく出るものを返す
        /// </summary>
        /// <param name="p_配列">本道 (unitig の 1 つの向き)</param>
        /// <param name="p_入口">入口の k-mer の始まり</param>
        /// <param name="p_塩基">分かれ目の位置に来る、本道と違う塩基</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>候補 (どの道も控えに足りなければ null)</returns>
        private static 候補? Get_最もよい道(string p_配列, int p_入口, char p_塩基, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_位置 = p_入口 + l_k長;
            var l_入口の後 = p_配列.Substring(p_入口 + 1, l_k長 - 1);
            候補? l_最良 = null;
            var l_最良の数 = -1;

            // 置換: 位置の塩基を替える。出口は位置 + 1 から
            // 挿入: 位置の前に塩基を足す。出口は位置から
            // 欠失: 位置の塩基を除く (次の塩基が分かれ目の塩基と同じとき)。出口は位置 + 1 から
            var l_道群 = new List<(string A_少数側, string A_本道)>
            {
                (l_入口の後 + p_塩基 + p_配列.Substring(l_位置 + 1, l_k長 - 1), p_配列.Substring(p_入口 + 1, (2 * l_k長) - 1)),
                (l_入口の後 + p_塩基 + p_配列.Substring(l_位置, l_k長 - 1), p_配列.Substring(p_入口 + 1, (2 * l_k長) - 2)),
            };
            if (p_配列[l_位置 + 1] == p_塩基)
            {
                l_道群.Add((l_入口の後 + p_配列.Substring(l_位置 + 1, l_k長 - 1), p_配列.Substring(p_入口 + 1, (2 * l_k長) - 1)));
            }

            foreach (var (l_作った少数側, l_作った本道) in l_道群)
            {
                // 連続 (ホモポリマー) の中の挿入・欠失では、2 本が出口の k-1 塩基より長く同じ配列で終わる。泡は早く合流するので、余分な共通の尾を除く
                var l_共通の尾 = Get_共通の尾の長さ(l_作った少数側, l_作った本道);
                var l_除く = l_共通の尾 - (l_k長 - 1);
                var (l_少数側, l_本道) = (l_作った少数側[..^l_除く], l_作った本道[..^l_除く]);
                if (l_少数側.Length < l_k長 || l_本道.Length < l_k長)
                {
                    continue;
                }

                var l_数 = Get_控えに出る数(l_少数側, p_索引, out var l_Has信頼);

                var l_kmer数 = l_少数側.Length - l_k長 + 1;
                if (l_Has信頼 || l_数 < C_控えに出る割合の下限 * l_kmer数 || l_数 <= l_最良の数)
                {
                    continue;
                }

                l_最良の数 = l_数;
                l_最良 = new 候補(l_本道, l_少数側, Get_種類(l_本道, l_少数側, l_k長), Get_鍵(l_本道, l_少数側), 0D);
            }

            // 索引の出現回数で見て割合が下限よりはっきり小さいものは、元のリードで数えるまでもない (数える道の k-mer を減らして、時間とメモリを抑える)
            if (l_最良 is not null && Get_中央値(l_最良.A_少数側, p_索引, p_Is控え: true) < C_索引で見る割合の下限 * Get_中央値(l_最良.A_本道, p_索引, p_Is控え: false))
            {
                return null;
            }

            return l_最良;
        }

        /// <summary>
        /// 道の k-mer の、索引での出現回数の中央値
        /// </summary>
        /// <param name="p_道">道</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_Is控え">控えの出現回数で見るか (偽なら信頼できる集合の出現回数)</param>
        /// <returns>中央値</returns>
        private static double Get_中央値(string p_道, TrustedKmerIndex p_索引, bool p_Is控え)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_道);
            var l_回数 = new List<ulong>();
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                var l_kmer = l_塩基列.AsSpan(l_位置, l_k長);
                l_回数.Add(p_Is控え ? p_索引.Get_控えカバレッジ(l_kmer) : p_索引.Get_カバレッジ(l_kmer));
            }

            l_回数.Sort();
            return l_回数.Count == 0 ? 0D : l_回数[l_回数.Count / 2];
        }

        /// <summary>
        /// 2 本の配列の、末尾から同じ塩基が続く長さ
        /// </summary>
        /// <param name="p_配列1">配列</param>
        /// <param name="p_配列2">もう 1 本の配列</param>
        /// <returns>長さ</returns>
        private static int Get_共通の尾の長さ(string p_配列1, string p_配列2)
        {
            var l_長さ = 0;
            while (l_長さ < p_配列1.Length && l_長さ < p_配列2.Length && p_配列1[^(l_長さ + 1)] == p_配列2[^(l_長さ + 1)])
            {
                l_長さ++;
            }

            return l_長さ;
        }

        /// <summary>
        /// 道の k-mer のうち控えに C_控えの下限 回以上出るものの数
        /// </summary>
        /// <param name="p_道">道</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_Has信頼">信頼できる k-mer を含むか (含むなら別の所と繋がるので泡にならない)</param>
        /// <returns>数</returns>
        private static int Get_控えに出る数(string p_道, TrustedKmerIndex p_索引, out bool p_Has信頼)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_道);
            var l_数 = 0;
            p_Has信頼 = false;
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                var l_kmer = l_塩基列.AsSpan(l_位置, l_k長);
                if (p_索引.Haskmer(l_kmer))
                {
                    p_Has信頼 = true;
                    return l_数;
                }

                if (p_索引.Get_控えカバレッジ(l_kmer) >= C_控えの下限)
                {
                    l_数++;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 泡の違いの種類 (BubblePopper の泡の見つけ方と同じ決め方)
        /// </summary>
        /// <param name="p_本道">本道</param>
        /// <param name="p_少数側">少数側の道</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>種類</returns>
        private static 泡の種類 Get_種類(string p_本道, string p_少数側, int p_k長)
        {
            var l_Is短い = p_本道.Length <= (2 * p_k長) + 1 && p_少数側.Length <= (2 * p_k長) + 1;
            return l_Is短い && BubblePopper.Isホモポリマーのずれ(p_本道, p_少数側) ? 泡の種類.ホモポリマー
                : l_Is短い && BubblePopper.Get_置換の数(p_本道, p_少数側) == 1 ? 泡の種類.置換
                : 泡の種類.その他;
        }

        /// <summary>
        /// 同じ泡を 1 つにまとめる鍵 (2 本の道の正規向きを並べたもの)
        /// </summary>
        /// <param name="p_本道">本道</param>
        /// <param name="p_少数側">少数側の道</param>
        /// <returns>鍵</returns>
        private static string Get_鍵(string p_本道, string p_少数側)
        {
            return string.Join('|', new[] { UnitigBuilder.Get_正規向き(p_本道), UnitigBuilder.Get_正規向き(p_少数側), }.Order(StringComparer.Ordinal));
        }

        #endregion

        #region 内部型

        /// <summary>
        /// 拾い直す道の候補
        /// </summary>
        /// <param name="A_本道">本道の泡の中の道 (入口の k-mer の後の k-1 塩基から、出口の k-mer の頭の k-1 塩基まで)</param>
        /// <param name="A_少数側">少数側の道 (同じく入口の後から出口の頭まで)</param>
        /// <param name="A_種類">違いの種類</param>
        /// <param name="A_鍵">同じ泡をまとめる鍵</param>
        /// <param name="A_割合">元のリードで数えた少数側の割合 (数える前は 0)</param>
        internal sealed record 候補(string A_本道, string A_少数側, 泡の種類 A_種類, string A_鍵, double A_割合);

        #endregion
    }
}
