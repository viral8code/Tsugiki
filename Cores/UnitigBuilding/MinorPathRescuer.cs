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
    /// 1 つの違いの道が控えに足りないときは、k 以内に続く置換を控えの k-mer に沿って足した道も試す (準種の違いは近くに固まることがある)。
    /// 道の窓が unitig の端や分岐にかかる所は拾わない。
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

        /// <summary>
        /// 続く違いを足した少数側の道の長さの上限 (k の倍率。違いの広がりがおよそ 2k までの株を拾う)
        /// </summary>
        public const int C_続く違いの道の長さの倍率 = 4;

        /// <summary>
        /// 続く違いを足した道の、どの違いの窓も元のリードで少数側の道の深さのこの比以上あること
        /// </summary>
        public const double C_違いの窓の深さの比 = 0.5D;

        /// <summary>
        /// 続く違いを足した道を折り返しとみる、本道に無い短い配列のうち本道の逆相補に見つかるものの割合の下限
        /// </summary>
        public const double C_折り返しの道の割合 = 0.5D;

        /// <summary>
        /// 少数側の道の信頼できる k-mer を、控えと同じに扱う出現回数の上限 (入口のまわりの本道の出現回数の中央値に対する比)
        /// </summary>
        public const double C_信頼を控えと見る比 = 0.5D;

        /// <summary>
        /// 少数側の道と本道の k-mer を分ける区切りの数 (区切りごとに、本道に対する少数側の比が、道全体の比の C_違いの窓の深さの比 倍以上あること)
        /// </summary>
        public const int C_区切りの数 = 4;

        /// <summary>
        /// 続く違いを延ばすときに試す挿入と欠失の長さの上限
        /// </summary>
        public const int C_挿入欠失の最長 = 3;

        /// <summary>
        /// 控えが欠けた所で次の塩基を選ぶとき、先を見る塩基の数
        /// </summary>
        public const int C_先を見る数 = 8;

        /// <summary>
        /// 少数側の候補を探すとき、並列に見る入口の区切りの長さ
        /// </summary>
        public const int C_入口の区切り = 4096;

        /// <summary>
        /// 道の末尾の k-mer を、詰めた値を 1 塩基ずつずらして引く k 長の上限 (両向きのkmer で持てる長さ)
        /// </summary>
        private const int C_ずらして引くkの上限 = 63;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// カットオフ未満で落ちた少数側の道を拾い直し、多数側を通した本物の違いとして返す (索引も unitig も変えない)
        /// </summary>
        /// <param name="p_unitig群">多数側を通した後の unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (カットオフ未満の k-mer を控えていること)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_除くkmer">少数側の道がこの k-mer (正規向き) を 1 つでも含むなら拾わない (もう残した少数側と同じ違い)</param>
        /// <param name="p_本体のkmerの鍵">少数側の道の k-mer (正規向きの文字列のハッシュ) がこの中にあれば拾わない (本体の別の所の写し)。null なら見ない</param>
        /// <param name="p_Is信頼の枝も見る">分かれ目の k-mer が信頼できる k-mer でも、本道より十分浅ければ控えと同じに見るか (組み上げと違う k の索引で拾い直すとき)</param>
        /// <returns>拾い直した少数側 (多数側を通した泡として、拾い直した印付き)</returns>
        public static List<変異の泡> Get_拾い直した変異(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, IReadOnlySet<string> p_除くkmer, IReadOnlySet<int>? p_本体のkmerの鍵 = null, bool p_Is信頼の枝も見る = false)
        {
            if (p_索引.A_控えkmer数 == 0)
            {
                return [];
            }

            var l_k長 = p_索引.A_k長;
            var l_候補 = Get_候補(p_unitig群, p_索引, p_Is信頼の枝も見る).Where(x => !Get_kmer群(x.A_少数側, l_k長).Any(y => p_除くkmer.Contains(y) || (p_本体のkmerの鍵?.Contains(Get_kmerの鍵(y)) ?? false))).ToList();
            if (l_候補.Count == 0)
            {
                return [];
            }

            // 続く違いを足した道は、違いごとにそれを含む k-mer の窓も数える (読み誤りの違いを繋げた道は、その窓だけ浅い)
            List<string> l_数える道 = [];
            // 区切りの窓は、少数側の道と本道を同じ数に分けて数える (分子の端に近い所では、どちらの道もリードが端へ向かって減る)
            List<(int A_本道, int A_少数側, int A_窓の始まり, int A_窓の数, int A_区切りの始まり, int A_区切りの数)> l_番号 = [];
            foreach (var l_候 in l_候補)
            {
                var l_窓群 = Get_違いの窓群(l_候, l_k長);
                var (l_少数側の区切り, l_本道の区切り) = (Get_区切りの窓群(l_候.A_少数側, l_k長), Get_区切りの窓群(l_候.A_本道, l_k長));
                var l_区切り = l_少数側の区切り.Count == l_本道の区切り.Count ? l_少数側の区切り.Count : 0;
                l_番号.Add((l_数える道.Count, l_数える道.Count + 1, l_数える道.Count + 2, l_窓群.Count, l_数える道.Count + 2 + l_窓群.Count, l_区切り));
                l_数える道.Add(l_候.A_本道);
                l_数える道.Add(l_候.A_少数側);
                l_数える道.AddRange(l_窓群);
                l_数える道.AddRange(l_少数側の区切り.Take(l_区切り));
                l_数える道.AddRange(l_本道の区切り.Take(l_区切り));
            }

            var l_深さ群 = p_深さ計.Get_深さ群(l_数える道);
            List<(候補 A_候補, 変異の泡 A_泡)> l_通った = [];
            for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
            {
                var l_候 = l_候補[l_番];
                var (l_本道の深さ, l_少数側の深さ) = (l_深さ群[l_番号[l_番].A_本道], l_深さ群[l_番号[l_番].A_少数側]);
                if (Enumerable.Range(l_番号[l_番].A_窓の始まり, l_番号[l_番].A_窓の数).Any(i => l_深さ群[i].A_合計 < C_違いの窓の深さの比 * l_少数側の深さ.A_合計))
                {
                    continue;
                }

                // 区切りごとに、少数側の割合が道全体の割合の C_違いの窓の深さの比 倍以上あること (近くに別の違いを持つ株の、その違いの所を本道の塩基にした道は、その違いを含む区切りだけ浅い。
                // 続く違いを延ばせなかった道 (延びが浅くて途切れた、unitig の端に届いた) を、無い組み合わせの 1 つの違いの道として書かないため)
                var (l_区切りの始まり, l_区切りの数) = (l_番号[l_番].A_区切りの始まり, l_番号[l_番].A_区切りの数);
                var l_全体の比 = l_少数側の深さ.A_合計 / Math.Max(1D, l_本道の深さ.A_合計);
                if (Enumerable.Range(0, l_区切りの数).Any(i => l_深さ群[l_区切りの始まり + i].A_合計 < C_違いの窓の深さの比 * l_全体の比 * l_深さ群[l_区切りの始まり + l_区切りの数 + i].A_合計))
                {
                    continue;
                }

                // 多数側を通すのは割合が C_通す割合の上限 以下のときだけ (間引きの偏りで多めに見えた違いは、通しで書けないので拾わない)
                if (l_少数側の深さ.A_合計 < l_本道の深さ.A_合計
                    && BubblePopper.Get_割合(l_少数側の深さ, l_本道の深さ) <= TipClipper.C_通す割合の上限
                    && BubblePopper.Get_判定(l_候.A_本道, l_候.A_少数側, l_候.A_種類, l_本道の深さ, l_少数側の深さ, p_Is比で片鎖を見る: true) == 泡の判定.変異)
                {
                    l_通った.Add((l_候, new 変異の泡(l_候.A_本道, l_候.A_少数側, l_候.A_種類, l_本道の深さ.A_合計, l_少数側の深さ.A_合計, A_Is通した: true) { A_Is拾い直した = true }));
                }
            }

            var l_結果 = Get_含まれる道を除いた変異(l_通った, p_索引);

            Logger.V_出力(メッセージID.少数側を拾い直した, l_候補.Count, l_結果.Count);
            foreach (var l_泡 in l_結果)
            {
                Logger.V_出力(メッセージID.少数派を別に残した, l_泡.A_種類, l_泡.A_多数側の道.Length, l_泡.A_少数側の道.Length, l_泡.A_多数側の深さ, l_泡.A_少数側の深さ, l_泡.A_割合 * 100D);
            }

            return l_結果;
        }

        /// <summary>
        /// 拾い直した少数側のうち、控えに出る k-mer がすべて、違いをより多く持つ別の少数側の道に含まれるものを除く
        /// </summary>
        /// <remarks>
        /// 近くに固まった違いを持つ株の違いを 1 つだけ持つ道 (残りの違いの所は本道の塩基) は、控えに出る k-mer が半分以上あると、元のリードの数えの中央値でも通ってしまう。
        /// 同じ違いを全部持つ道も拾えたときは、そちらだけを残す (無い組み合わせの配列を書かない)。
        /// </remarks>
        /// <param name="p_通った">判定を通った候補と泡 (候補の順)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <returns>残す泡 (候補の順)</returns>
        internal static List<変異の泡> Get_含まれる道を除いた変異(IReadOnlyList<(候補 A_候補, 変異の泡 A_泡)> p_通った, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_全部 = p_通った.Select(x => Get_kmer群(x.A_候補.A_少数側, l_k長).ToHashSet(StringComparer.Ordinal)).ToList();
            var l_控えに出る = p_通った.Select(x => Get_kmer群(x.A_候補.A_少数側, l_k長).Where(y => p_索引.Get_控えカバレッジ(Util.V_変換_塩基列(y)) >= C_控えの下限).ToList()).ToList();
            var l_違いの数 = p_通った.Select(x => Get_違いの数(x.A_候補.A_本道, x.A_候補.A_少数側)).ToList();
            List<変異の泡> l_結果 = [];
            for (var l_番 = 0; l_番 < p_通った.Count; l_番++)
            {
                var l_Is含まれる = l_控えに出る[l_番].Count > 0 && Enumerable.Range(0, p_通った.Count).Any(j => j != l_番 && l_違いの数[j] > l_違いの数[l_番] && l_控えに出る[l_番].All(l_全部[j].Contains));
                if (!l_Is含まれる)
                {
                    l_結果.Add(p_通った[l_番].A_泡);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 続く違いを足した道の、違いごとの窓 (その違いを含む k-mer だけからなる少数側の道の部分) と、隣り合う 2 つの違いを両方含む k-mer の窓
        /// </summary>
        /// <param name="p_候補">候補</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>窓群 (1 つの違いの道なら空)</returns>
        private static List<string> Get_違いの窓群(候補 p_候補, int p_k長)
        {
            if (p_候補.A_違いの位置 is not { } l_位置群)
            {
                return [];
            }

            // 違いごとの窓と、隣り合う 2 つの違いを両方含む k-mer の窓 (別々の株の違いを継いだ道は、両方を含む窓だけ浅い)
            var l_窓群 = l_位置群.Select(x => (A_始まり: Math.Max(0, x - p_k長 + 1), A_終わり: Math.Min(p_候補.A_少数側.Length, x + p_k長))).ToList();
            l_窓群.AddRange(l_位置群.Zip(l_位置群.Skip(1)).Select(x => (A_始まり: Math.Max(0, x.Second - p_k長 + 1), A_終わり: Math.Min(p_候補.A_少数側.Length, x.First + p_k長))));
            return [.. l_窓群.Where(x => x.A_終わり - x.A_始まり >= p_k長).Select(x => p_候補.A_少数側[x.A_始まり..x.A_終わり])];
        }

        /// <summary>
        /// 道の k-mer を C_区切りの数 つに分けた区切りの窓 (k-mer が区切りの数より少なければ空)
        /// </summary>
        /// <param name="p_道">道</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>窓群</returns>
        internal static List<string> Get_区切りの窓群(string p_道, int p_k長)
        {
            var l_kmer数 = p_道.Length - p_k長 + 1;
            List<string> l_窓群 = [];
            if (l_kmer数 >= C_区切りの数)
            {
                for (var l_番 = 0; l_番 < C_区切りの数; l_番++)
                {
                    var (l_始まり, l_終わり) = (l_番 * l_kmer数 / C_区切りの数, (l_番 + 1) * l_kmer数 / C_区切りの数);
                    l_窓群.Add(p_道.Substring(l_始まり, l_終わり - l_始まり + p_k長 - 1));
                }
            }

            return l_窓群;
        }

        /// <summary>
        /// 少数側の道の信頼できる k-mer を控えと同じに扱う出現回数の上限 (入口のまわりの本道の出現回数の中央値の C_信頼を控えと見る比 倍)
        /// </summary>
        /// <param name="p_配列">本道</param>
        /// <param name="p_入口">入口の k-mer の始まり</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>上限</returns>
        private static double Get_信頼の上限(string p_配列, int p_入口, TrustedKmerIndex p_索引)
        {
            return C_信頼を控えと見る比 * Get_中央値(p_配列.Substring(p_入口, 2 * p_索引.A_k長), p_索引, p_Is控え: false, 0D);
        }

        /// <summary>
        /// k-mer (正規向きの文字列) の鍵 (本体の k-mer の集合を軽く持つためのハッシュ。偶々同じ鍵になると、その候補を余分に捨てるだけ)
        /// </summary>
        /// <param name="p_kmer">正規向きの k-mer</param>
        /// <returns>鍵</returns>
        public static int Get_kmerの鍵(string p_kmer)
        {
            return StringComparer.Ordinal.GetHashCode(p_kmer);
        }

        /// <summary>
        /// 道の k-mer (正規向き) を順に返す
        /// </summary>
        /// <param name="p_道">道</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>k-mer 群</returns>
        public static IEnumerable<string> Get_kmer群(string p_道, int p_k長)
        {
            for (var l_位置 = 0; l_位置 + p_k長 <= p_道.Length; l_位置++)
            {
                yield return UnitigBuilder.Get_正規向き(p_道.Substring(l_位置, p_k長));
            }
        }

        /// <summary>
        /// 少数側の道が本道と違う塩基の数のおおよそ (長さが同じなら置換の数、違えば長さの差に、頭と尾の一致を除いた短い側の長さを足す)
        /// </summary>
        /// <param name="p_本道">本道</param>
        /// <param name="p_少数側">少数側の道</param>
        /// <returns>数</returns>
        private static int Get_違いの数(string p_本道, string p_少数側)
        {
            if (p_本道.Length == p_少数側.Length)
            {
                return Enumerable.Range(0, p_本道.Length).Count(i => p_本道[i] != p_少数側[i]);
            }

            var l_頭 = 0;
            while (l_頭 < p_本道.Length && l_頭 < p_少数側.Length && p_本道[l_頭] == p_少数側[l_頭])
            {
                l_頭++;
            }

            var l_尾 = Get_共通の尾の長さ(p_本道, p_少数側);
            var l_短い = Math.Min(p_本道.Length, p_少数側.Length);
            return Math.Abs(p_本道.Length - p_少数側.Length) + Math.Max(0, l_短い - l_頭 - l_尾);
        }

        /// <summary>
        /// unitig の中で、控えの k-mer へ 1 塩基違いで分かれる所から、少数側の道の候補を作る (索引は変えない、深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (控えを持つ)</param>
        /// <param name="p_Is信頼の枝も見る">分かれ目の k-mer が信頼できる k-mer でも、本道より十分浅ければ控えと同じに見るか</param>
        /// <returns>本道と少数側の道の組 (同じ泡は 1 つにまとめ、鍵の順)</returns>
        internal static List<候補> Get_候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, bool p_Is信頼の枝も見る = false)
        {
            var l_k長 = p_索引.A_k長;
            var l_見つけた = new ConcurrentBag<候補>();
            // unitig の向きごとの配列を、入口の範囲で区切って並列に見る (長い unitig が 1 本だけのデータでも、スレッドを使い切る)
            var l_向き群 = p_unitig群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }).Select(static x => (A_配列: x, A_塩基列: Util.V_変換_塩基列(x))).ToList();
            var l_区切り群 = l_向き群.SelectMany((x, i) => Enumerable.Range(0, (Math.Max(0, x.A_配列.Length - (2 * l_k長)) + C_入口の区切り - 1) / C_入口の区切り).Select(j => (A_向き: i, A_開始: j * C_入口の区切り))).ToList();
            _ = Parallel.ForEach(l_区切り群, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_区切り =>
            {
                var (l_配列, l_塩基列) = l_向き群[l_区切り.A_向き];
                foreach (var l_候 in Get_候補_1本(l_配列, l_塩基列, l_区切り.A_開始, l_区切り.A_開始 + C_入口の区切り, p_索引, p_Is信頼の枝も見る))
                {
                    l_見つけた.Add(l_候);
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
        /// <param name="p_塩基列">その塩基 ID 列</param>
        /// <param name="p_開始">見る入口の始まり</param>
        /// <param name="p_終わり">見る入口の終わり (含まない)</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_Is信頼の枝も見る">分かれ目の k-mer が信頼できる k-mer でも、本道より十分浅ければ控えと同じに見るか</param>
        /// <returns>候補</returns>
        private static List<候補> Get_候補_1本(string p_配列, byte[] p_塩基列, int p_開始, int p_終わり, TrustedKmerIndex p_索引, bool p_Is信頼の枝も見る)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = p_塩基列;
            var l_次 = new byte[l_k長];
            両向きのkmer l_入口の値 = default;
            List<候補> l_結果 = [];

            // 入口の k-mer は p_配列[l_入口..(l_入口 + k)]、違いは位置 l_入口 + k から。前後に k 塩基以上の本道が要る
            for (var l_入口 = p_開始; l_入口 < p_終わり && l_入口 + (2 * l_k長) + 1 <= p_配列.Length; l_入口++)
            {
                var l_位置 = l_入口 + l_k長;
                l_塩基列.AsSpan(l_入口 + 1, l_k長 - 1).CopyTo(l_次);
                l_入口の値 = l_入口 == p_開始 ? Get_値(l_塩基列.AsSpan(l_入口, l_k長)) : Get_次の値(l_入口の値, l_塩基列[l_位置 - 1], l_k長);
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    if (l_塩基 == l_塩基列[l_位置])
                    {
                        continue;
                    }

                    l_次[^1] = l_塩基;
                    var l_次の値 = Get_次の値(l_入口の値, l_塩基, l_k長);
                    if (Is信頼(l_次, l_次の値, p_索引)
                        ? !p_Is信頼の枝も見る || Get_信頼の回数(l_次, l_次の値, p_索引) > Get_信頼の上限(p_配列, l_入口, p_索引)
                        : Get_控えの回数(l_次, l_次の値, p_索引) < C_控えの下限)
                    {
                        continue;
                    }

                    if (Get_最もよい道(p_配列, l_塩基列, l_入口, Util.Get_塩基文字(l_塩基), p_索引) is { } l_候)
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
        /// <param name="p_塩基列">本道の塩基 ID 列</param>
        /// <param name="p_入口">入口の k-mer の始まり</param>
        /// <param name="p_塩基">分かれ目の位置に来る、本道と違う塩基</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>候補 (どの道も控えに足りなければ null)</returns>
        private static 候補? Get_最もよい道(string p_配列, byte[] p_塩基列, int p_入口, char p_塩基, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_位置 = p_入口 + l_k長;
            var l_入口の後 = p_配列.Substring(p_入口 + 1, l_k長 - 1);
            候補? l_最良 = null;
            var l_最良の数 = -1;
            var l_Is全部出る = false;
            // 少数側の k-mer が浅い株の断片としてカットオフを越えていても (間引きで少数側のリードが多めに残り、割合が膨らむ)、本道より浅ければ控えと同じに扱う。
            // 本物の割合は後で元のリードで数えて確かめる (本道と同じくらい深い別の所の写しは、そこで割合が上限を超えて落ちる)
            var l_信頼の上限 = Get_信頼の上限(p_配列, p_入口, p_索引);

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

                var l_数 = Get_控えに出る数(l_少数側, p_索引, l_信頼の上限, out var l_Has信頼);

                var l_kmer数 = l_少数側.Length - l_k長 + 1;
                if (l_Has信頼 || l_数 < C_控えに出る割合の下限 * l_kmer数 || l_数 <= l_最良の数)
                {
                    continue;
                }

                l_最良の数 = l_数;
                l_最良 = new 候補(l_本道, l_少数側, Get_種類(l_本道, l_少数側, l_k長), Get_鍵(l_本道, l_少数側), 0D);
                l_Is全部出る = l_数 == l_kmer数;
            }

            // k 以内に続く置換を控えに沿って足した道も試し、控えに出る k-mer が 1 つの違いの道より多ければそちらを取る (置換・挿入・欠失の後の本道の続きの位置から)。
            // 違いが k の半分ほど離れていると、1 つの違いの道も控えに半分出るので、足りなかったときだけでなく比べる。
            // 1 つの違いの道の k-mer が全部控えに出るなら、k 以内に同じ株の続く違いは無い (読み誤りの枝の大半もここで済むので、延ばさない)
            if (!l_Is全部出る)
            {
                var l_続き群 = new List<int> { l_位置 + 1, l_位置, };
                if (p_配列[l_位置 + 1] == p_塩基)
                {
                    l_続き群.Add(l_位置 + 2);
                }

                foreach (var l_続き in l_続き群)
                {
                    if (Get_続く違いを足した道(p_配列, p_塩基列, p_入口, l_入口の後 + p_塩基, l_続き, p_索引, l_信頼の上限) is not { } l_道)
                    {
                        continue;
                    }

                    var l_数 = Get_控えに出る数(l_道.A_少数側, p_索引, l_信頼の上限, out var l_Has信頼);
                    var l_kmer数 = l_道.A_少数側.Length - l_k長 + 1;
                    if (l_Has信頼 || l_数 < C_控えに出る割合の下限 * l_kmer数 || l_数 <= l_最良の数)
                    {
                        continue;
                    }

                    l_最良の数 = l_数;
                    l_最良 = new 候補(l_道.A_本道, l_道.A_少数側, Get_種類(l_道.A_本道, l_道.A_少数側, l_k長), Get_鍵(l_道.A_本道, l_道.A_少数側), 0D) { A_違いの位置 = l_道.A_違いの位置 };
                }
            }

            // 索引の出現回数で見て割合が下限よりはっきり小さいものは、元のリードで数えるまでもない (数える道の k-mer を減らして、時間とメモリを抑える)
            if (l_最良 is not null && Get_中央値(l_最良.A_少数側, p_索引, p_Is控え: true, l_信頼の上限) < C_索引で見る割合の下限 * Get_中央値(l_最良.A_本道, p_索引, p_Is控え: false, 0D))
            {
                return null;
            }

            return l_最良;
        }

        /// <summary>
        /// 最初の違いの後を、控えの k-mer に沿って 1 塩基ずつ延ばし、本道と k-1 塩基続けて同じになったら閉じた道を返す
        /// </summary>
        /// <remarks>
        /// 延ばす塩基は、本道の (違いの後の位置を揃えた) 塩基を既定とし、控えにより多く (C_控えの下限 回以上) 出る別の塩基があればそちらを取る (置換とみる)。
        /// 控えに出ない所は本道の塩基のまま延ばすので、浅い所が途中にあっても道は切れない (控えに出る割合と元のリードの数えで後から確かめる)。
        /// 最初の違いのほかに違いがなければ、1 つの違いの道と同じなので返さない。どれかの違いを含む k-mer が控えに半分も出なければ (読み誤りを繋げた道)、返さない。
        /// </remarks>
        /// <param name="p_配列">本道 (unitig の 1 つの向き)</param>
        /// <param name="p_塩基列">本道の塩基 ID 列</param>
        /// <param name="p_入口">入口の k-mer の始まり</param>
        /// <param name="p_頭">少数側の道の頭 (入口の後の k-1 塩基と、最初の違いの塩基)</param>
        /// <param name="p_続き">最初の違いの後に揃う本道の位置</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_信頼の上限">信頼できる k-mer でも、出現回数がこれ以下なら控えと同じに扱う</param>
        /// <returns>少数側の道と本道 (入口の後から出口の頭まで) と、少数側の道の中の違いの位置。作れなければ null</returns>
        internal static (string A_少数側, string A_本道, List<int> A_違いの位置)? Get_続く違いを足した道(string p_配列, byte[] p_塩基列, int p_入口, string p_頭, int p_続き, TrustedKmerIndex p_索引, double p_信頼の上限)
        {
            var l_k長 = p_索引.A_k長;
            var l_上限 = C_続く違いの道の長さの倍率 * l_k長;
            // 道は塩基 ID の並びで持ち、次の塩基の候補を末尾に書いて、末尾の k 塩基をそのまま k-mer として引く (先を見るときはその後に本道の塩基を並べる)
            var l_道 = new byte[l_上限 + C_先を見る数 + C_挿入欠失の最長 + 1];
            Util.V_変換_塩基列(p_頭).CopyTo(l_道, 0);
            var l_長さ = p_頭.Length;
            var l_位置 = p_続き;
            var l_同じ数 = 0;
            List<int> l_違いの位置 = [p_頭.Length - 1];
            // 最初の違いを含む k-mer (道の頭から k 個) のうち控えに出ないものの数。半分を超えたら、後の確かめで落ちるので打ち切る
            var l_末尾 = Get_値(l_道.AsSpan(p_頭.Length - l_k長, l_k長));
            var l_最初の違いで欠ける数 = (Get_少数側の回数(l_道.AsSpan(p_頭.Length - l_k長, l_k長), l_末尾, p_索引, p_信頼の上限) ?? 0UL) >= C_控えの下限 ? 0 : 1;
            while (l_同じ数 < l_k長 - 1)
            {
                if (l_位置 >= p_配列.Length || l_長さ >= l_上限)
                {
                    return null;
                }

                var l_本道の塩基 = p_塩基列[l_位置];
                var l_kmer = l_道.AsSpan(l_長さ - l_k長 + 1, l_k長);
                l_道[l_長さ] = l_本道の塩基;
                var (l_取る塩基, l_最多) = (l_本道の塩基, Get_少数側の回数(l_kmer, Get_次の値(l_末尾, l_本道の塩基, l_k長), p_索引, p_信頼の上限) ?? 0UL);
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    if (l_塩基 == l_本道の塩基)
                    {
                        continue;
                    }

                    l_道[l_長さ] = l_塩基;
                    var l_回数 = Get_少数側の回数(l_kmer, Get_次の値(l_末尾, l_塩基, l_k長), p_索引, p_信頼の上限) ?? 0UL;
                    if (l_回数 >= C_控えの下限 && l_回数 > l_最多)
                    {
                        (l_取る塩基, l_最多) = (l_塩基, l_回数);
                    }
                }

                // 本道の塩基より控えに多く出る塩基があるか、どの塩基も控えに足りない (浅くて欠けた) 所では、その先の k-mer に控えがよく出る手を選ぶ。
                // 手は、本道の塩基・置換のほかに、C_挿入欠失の最長 塩基までの挿入と欠失 (2 つ目より後の違いが挿入・欠失の株)
                if (l_取る塩基 != l_本道の塩基 || l_最多 < C_控えの下限)
                {
                    var (l_塩基群, l_進み) = Get_先を見て選ぶ手(l_道, l_長さ, p_塩基列, l_位置, p_索引, p_信頼の上限, l_最多 >= C_控えの下限 ? l_取る塩基 : l_本道の塩基);
                    if (l_塩基群.Length != 1 || l_進み != 1)
                    {
                        // 挿入 (本道を進めずに塩基を足す) か欠失 (本道を飛ばす)。足した塩基は違い、欠失は継ぎ目の後の塩基を違いの位置とする (継ぎ目をまたぐ k-mer が窓に入る)
                        if (l_長さ + l_塩基群.Length >= l_上限 || l_位置 + l_進み > p_配列.Length)
                        {
                            return null;
                        }

                        // 長い連続 (ホモポリマー) の長さだけを変える挿入・欠失は、PCR や読み取りのずれと見分けられないので、道を作らない
                        if (Isホモポリマーの長さ違い(p_塩基列, l_位置, l_塩基群, l_進み))
                        {
                            return null;
                        }

                        for (var l_番 = 0; l_番 < l_塩基群.Length; l_番++)
                        {
                            l_道[l_長さ] = l_塩基群[l_番];
                            l_末尾 = Get_次の値(l_末尾, l_塩基群[l_番], l_k長);
                            l_長さ++;
                        }

                        l_位置 += l_進み;

                        // ずれを戻した後の本道に揃えて、道の末尾から本道と同じ塩基を数え直す (欠失の前の置換に見えた塩基や、本道の繰り返しと同じ挿入は違いでない。
                        // 繰り返しの中の欠失は継ぎ目が前へずれるので、最初の違いより前まで数える)。
                        // 同じ所の前が継ぎ目なので、その最初の塩基を違いの位置とし (継ぎ目をまたぐ k-mer が窓に入る)、同じ所の中の違いの印は消す
                        l_同じ数 = 0;
                        while (l_同じ数 < l_長さ - 1 && l_位置 - 1 - l_同じ数 >= 0 && l_道[l_長さ - 1 - l_同じ数] == p_塩基列[l_位置 - 1 - l_同じ数])
                        {
                            l_同じ数++;
                        }

                        var l_継ぎ目の後 = l_長さ - l_同じ数;
                        _ = l_違いの位置.RemoveAll(x => x >= l_継ぎ目の後);
                        for (var l_番 = l_長さ - l_塩基群.Length; l_番 < l_継ぎ目の後; l_番++)
                        {
                            if (l_違いの位置.Count == 0 || l_番 > l_違いの位置[^1])
                            {
                                l_違いの位置.Add(l_番);
                            }
                        }

                        if (l_同じ数 > 0 && (l_違いの位置.Count == 0 || l_継ぎ目の後 > l_違いの位置[^1]))
                        {
                            l_違いの位置.Add(l_継ぎ目の後);
                        }

                        continue;
                    }

                    l_取る塩基 = l_塩基群[0];
                }

                l_道[l_長さ] = l_取る塩基;
                l_末尾 = Get_次の値(l_末尾, l_取る塩基, l_k長);
                if (l_長さ - (p_頭.Length - 1) < l_k長 && (l_取る塩基 != l_本道の塩基 || l_最多 < C_控えの下限) && (Get_少数側の回数(l_道.AsSpan(l_長さ - l_k長 + 1, l_k長), l_末尾, p_索引, p_信頼の上限) ?? 0UL) < C_控えの下限 && ++l_最初の違いで欠ける数 > l_k長 - (int)Math.Ceiling(C_控えに出る割合の下限 * l_k長))
                {
                    return null;
                }

                l_長さ++;
                l_位置++;
                if (l_取る塩基 == l_本道の塩基)
                {
                    l_同じ数++;
                }
                else
                {
                    l_同じ数 = 0;
                    l_違いの位置.Add(l_長さ - 1);
                }
            }

            var l_少数側 = string.Concat(l_道.AsSpan(0, l_長さ).ToArray().Select(Util.Get_塩基文字));

            // 置換 1 つだけの道は 1 つの違いの道と同じなので返さない (挿入・欠失は長さが違うので、印が 1 つでも返す)
            if (l_違いの位置.Count < 2 && l_長さ == l_位置 - (p_入口 + 1))
            {
                return null;
            }

            // 違いの所の配列が、近くの本道の逆向きの写しなら、折り返し (ライブラリを作るときの癖) の道なので拾わない
            var l_まわりの始まり = Math.Max(0, p_入口 - (2 * l_k長));
            var l_まわり = p_配列[l_まわりの始まり..Math.Min(p_配列.Length, l_位置 + (2 * l_k長))];
            var (l_違いの頭, l_違いの尾) = (Math.Max(0, l_違いの位置[0] - TipClipper.C_折り返しの窓 + 1), Math.Min(l_長さ, l_違いの位置[^1] + TipClipper.C_折り返しの窓));
            if (Is折り返しの道(l_少数側[l_違いの頭..l_違いの尾], l_まわり))
            {
                return null;
            }

            // どの違いも、それを含む k-mer の半分以上が控えに出ること (近くの本物の違いに、偶々重なった読み誤りの違いを繋げた道を除く)
            foreach (var l_違い in l_違いの位置)
            {
                var (l_最初, l_最後) = (Math.Max(0, l_違い - l_k長 + 1), Math.Min(l_違い, l_長さ - l_k長));
                var l_出る = 0;
                両向きのkmer l_値 = default;
                for (var l_始まり = l_最初; l_始まり <= l_最後; l_始まり++)
                {
                    l_値 = l_始まり == l_最初 ? Get_値(l_道.AsSpan(l_始まり, l_k長)) : Get_次の値(l_値, l_道[l_始まり + l_k長 - 1], l_k長);
                    if ((Get_少数側の回数(l_道.AsSpan(l_始まり, l_k長), l_値, p_索引, p_信頼の上限) ?? 0UL) >= C_控えの下限)
                    {
                        l_出る++;
                    }
                }

                if (l_出る < C_控えに出る割合の下限 * (l_最後 - l_最初 + 1))
                {
                    return null;
                }
            }

            return (l_少数側, p_配列.Substring(p_入口 + 1, l_位置 - (p_入口 + 1)), l_違いの位置);
        }

        /// <summary>
        /// 続く違いの挿入・欠失が、本道の C_ホモポリマーの最短 塩基以上の連続の中で、同じ塩基を足すか除くだけのものか
        /// </summary>
        /// <param name="p_塩基列">本道 (塩基 ID)</param>
        /// <param name="p_位置">手の前に揃う本道の位置</param>
        /// <param name="p_塩基群">手の塩基 (欠失なら継ぎ目の後の 1 塩基、挿入なら足す塩基)</param>
        /// <param name="p_進み">本道の位置を進める数 (欠失は 1 + 欠失の長さ、挿入は 0)</param>
        /// <returns>連続の長さ違いなら真</returns>
        internal static bool Isホモポリマーの長さ違い(byte[] p_塩基列, int p_位置, byte[] p_塩基群, int p_進み)
        {
            var l_変わる塩基 = p_進み == 0 ? p_塩基群 : p_塩基列.AsSpan(p_位置, p_進み - 1).ToArray();
            if (l_変わる塩基.Length == 0 || l_変わる塩基.Any(x => x != l_変わる塩基[0]))
            {
                return false;
            }

            // 本道の位置のまわりで、その塩基が続く長さ (挿入は位置の前後、欠失は除く所を含む)
            var l_塩基 = l_変わる塩基[0];
            var (l_左, l_右) = (p_位置, p_位置);
            while (l_左 > 0 && p_塩基列[l_左 - 1] == l_塩基)
            {
                l_左--;
            }

            while (l_右 < p_塩基列.Length && p_塩基列[l_右] == l_塩基)
            {
                l_右++;
            }

            return l_右 - l_左 >= BubblePopper.C_ホモポリマーの最短;
        }

        /// <summary>
        /// 少数側の道の違いの所が、近くの本道の逆向きの写しか (本道に無い短い配列のうち、本道の逆相補に見つかるものが C_折り返しの割合 以上)
        /// </summary>
        /// <param name="p_違いの所">少数側の道の、最初の違いから最後の違いまで (違いを含む窓がどれも入るよう、前後に窓の長さ - 1 塩基を足したもの)</param>
        /// <param name="p_まわり">近くの本道</param>
        /// <returns>折り返しの道なら真</returns>
        internal static bool Is折り返しの道(string p_違いの所, string p_まわり)
        {
            var l_窓 = TipClipper.C_折り返しの窓;
            var l_逆のまわり = Util.V_逆相補(p_まわり);
            var (l_無い, l_逆にある) = (0, 0);
            for (var l_位置 = 0; l_位置 + l_窓 <= p_違いの所.Length; l_位置++)
            {
                var l_部分 = p_違いの所.AsSpan(l_位置, l_窓);
                if (p_まわり.AsSpan().Contains(l_部分, StringComparison.Ordinal))
                {
                    continue;
                }

                l_無い++;
                if (l_逆のまわり.AsSpan().Contains(l_部分, StringComparison.Ordinal))
                {
                    l_逆にある++;
                }
            }

            return l_無い > 0 && l_逆にある >= C_折り返しの道の割合 * l_無い;
        }

        /// <summary>
        /// 道の次の手を、手の塩基の後に本道の塩基を並べて C_先を見る数 + 1 塩基足したときに、足した塩基で終わる k-mer の控えの出現回数の和が最も大きいもので選ぶ
        /// </summary>
        /// <remarks>
        /// 手は、本道の塩基、置換 (別の塩基)、1 から C_挿入欠失の最長 塩基の欠失 (本道を飛ばした先の塩基)、1 塩基の挿入、同じ長さまでの挿入 (足す塩基を控えで 1 つずつ選ぶ) の順に見て、
        /// 和が控えの下限に届き、前の手より大きいときだけ取り替える (同じ和なら本道の塩基、短い違いを取る)。どれも足りなければ本道の塩基。
        /// 控えに多く出た塩基の置換か、本道の塩基・置換のどれかで先の k-mer まで全部控えに出るなら、挿入・欠失は見ない (速さのため)。
        /// 欠失や挿入の後は、置換とみると次の塩基から本道とずれ続けるが、ずれを戻した手だけが先の k-mer まで控えに出る。
        /// </remarks>
        /// <param name="p_道">ここまでの少数側の道 (塩基 ID。長さの後ろを先を見る作業に使う)</param>
        /// <param name="p_長さ">ここまでの道の長さ</param>
        /// <param name="p_塩基列">本道 (塩基 ID)</param>
        /// <param name="p_位置">次の塩基に揃う本道の位置</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_信頼の上限">信頼できる k-mer でも、出現回数がこれ以下なら控えと同じに扱う</param>
        /// <param name="p_先に見る塩基">控えに本道の塩基より多く出た塩基 (なければ本道の塩基)</param>
        /// <returns>道に足す塩基と、本道の位置を進める数 (本道の塩基と置換は 1 塩基で 1、欠失は 1 塩基で 1 + 欠失の長さ、挿入は足す塩基で 0)</returns>
        internal static (byte[] A_塩基群, int A_進み) Get_先を見て選ぶ手(byte[] p_道, int p_長さ, byte[] p_塩基列, int p_位置, TrustedKmerIndex p_索引, double p_信頼の上限, byte p_先に見る塩基)
        {
            var l_本道の塩基 = p_塩基列[p_位置];
            (byte[] A_塩基群, int A_進み) l_最良 = ([l_本道の塩基], 1);
            var (l_最多, l_Is最良は全部出る) = (0UL, false);
            var l_末尾 = Get_値(p_道.AsSpan(p_長さ - p_索引.A_k長, p_索引.A_k長));

            // 控えに多く出る塩基があれば、まずその置換を見て、先の k-mer まで全部控えに出るならそれを取る (置換の株の大半はここで済む)
            if (p_先に見る塩基 != l_本道の塩基 && Get_手の和(p_道, p_長さ, l_末尾, p_塩基列, p_位置, [p_先に見る塩基], 1, p_索引, p_信頼の上限) is { A_Is全部出る: true })
            {
                return ([p_先に見る塩基], 1);
            }

            // 本道の塩基と置換を見て、先の k-mer まで全部控えに出る手があれば、挿入・欠失は見ない (同じ和なら本道の塩基を取る)
            foreach (var (l_塩基群, l_進み) in Get_手群(p_塩基列, p_位置, p_Is挿入欠失: false))
            {
                if (Get_手の和(p_道, p_長さ, l_末尾, p_塩基列, p_位置, l_塩基群, l_進み, p_索引, p_信頼の上限) is { } l_結果 && l_結果.A_和 >= C_控えの下限 && l_結果.A_和 > l_最多)
                {
                    (l_最良, l_最多, l_Is最良は全部出る) = ((l_塩基群, l_進み), l_結果.A_和, l_結果.A_Is全部出る);
                }
            }

            if (l_Is最良は全部出る)
            {
                return l_最良;
            }

            // 長い挿入の手は先に作っておく (作るときも道の後ろを使うので、手を見ながら作ると書いた塩基を上書きし合う)
            var l_長い挿入群 = Get_長い挿入群(p_道, p_長さ, l_末尾, p_索引, p_信頼の上限).ToList();
            foreach (var (l_塩基群, l_進み) in Get_手群(p_塩基列, p_位置, p_Is挿入欠失: true).Concat(l_長い挿入群))
            {
                if (Get_手の和(p_道, p_長さ, l_末尾, p_塩基列, p_位置, l_塩基群, l_進み, p_索引, p_信頼の上限, p_Is頭が要る: true) is { } l_結果 && l_結果.A_和 >= C_控えの下限 && l_結果.A_和 > l_最多)
                {
                    (l_最良, l_最多) = ((l_塩基群, l_進み), l_結果.A_和);
                }
            }

            return l_最良;
        }

        /// <summary>
        /// 手の塩基を道の後ろに書き、その後に本道の塩基を並べて C_先を見る数 + 1 塩基にしたとき、足した塩基で終わる k-mer の控えの出現回数の和
        /// </summary>
        /// <param name="p_道">ここまでの少数側の道 (塩基 ID。長さの後ろを作業に使う)</param>
        /// <param name="p_長さ">ここまでの道の長さ</param>
        /// <param name="p_末尾">ここまでの道の末尾の k-mer</param>
        /// <param name="p_塩基列">本道 (塩基 ID)</param>
        /// <param name="p_位置">次の塩基に揃う本道の位置</param>
        /// <param name="p_塩基群">手の塩基</param>
        /// <param name="p_進み">本道の位置を進める数</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_信頼の上限">信頼できる k-mer でも、出現回数がこれ以下なら控えと同じに扱う</param>
        /// <param name="p_Is頭が要る">手の最初の塩基で終わる k-mer が控えに足りなければ見ないか (挿入・欠失は継ぎ目の k-mer が出ること。読み誤りの欠けた所で数を数えずに済ませる)</param>
        /// <returns>和と、足した塩基で終わる k-mer がどれも控えに C_控えの下限 回以上出るか (本道が先に足りなければ null)</returns>
        private static (ulong A_和, bool A_Is全部出る)? Get_手の和(byte[] p_道, int p_長さ, 両向きのkmer p_末尾, byte[] p_塩基列, int p_位置, byte[] p_塩基群, int p_進み, TrustedKmerIndex p_索引, double p_信頼の上限, bool p_Is頭が要る = false)
        {
            var l_k長 = p_索引.A_k長;
            var l_先の始まり = p_位置 + p_進み;
            var l_先 = Math.Min(C_先を見る数 + 1 - p_塩基群.Length, p_塩基列.Length - l_先の始まり);
            if (l_先 < 0)
            {
                return null;
            }

            p_塩基群.CopyTo(p_道, p_長さ);
            p_塩基列.AsSpan(l_先の始まり, l_先).CopyTo(p_道.AsSpan(p_長さ + p_塩基群.Length));
            var (l_和, l_Is全部出る) = (0UL, true);
            var l_値 = p_末尾;
            for (var l_終わり = p_長さ; l_終わり < p_長さ + p_塩基群.Length + l_先; l_終わり++)
            {
                l_値 = Get_次の値(l_値, p_道[l_終わり], l_k長);
                var l_回数 = Get_少数側の回数(p_道.AsSpan(l_終わり - l_k長 + 1, l_k長), l_値, p_索引, p_信頼の上限) ?? 0UL;
                if (p_Is頭が要る && l_終わり == p_長さ && l_回数 < C_控えの下限)
                {
                    return null;
                }

                l_和 += l_回数;
                l_Is全部出る &= l_回数 >= C_控えの下限;
            }

            return (l_和, l_Is全部出る);
        }

        /// <summary>
        /// 2 塩基から C_挿入欠失の最長 塩基の挿入の手を、足す塩基で終わる k-mer が控えに最も多く出る塩基を 1 つずつ選んで作る (並びをすべて試すと遅い)
        /// </summary>
        /// <param name="p_道">ここまでの少数側の道 (塩基 ID。長さの後ろを作業に使う)</param>
        /// <param name="p_長さ">ここまでの道の長さ</param>
        /// <param name="p_末尾">ここまでの道の末尾の k-mer</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_信頼の上限">信頼できる k-mer でも、出現回数がこれ以下なら控えと同じに扱う</param>
        /// <returns>挿入の手 (本道は進めない)</returns>
        private static IEnumerable<(byte[] A_塩基群, int A_進み)> Get_長い挿入群(byte[] p_道, int p_長さ, 両向きのkmer p_末尾, TrustedKmerIndex p_索引, double p_信頼の上限)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基群 = new List<byte>();
            var l_末尾 = p_末尾;
            for (var l_長さ = 1; l_長さ <= C_挿入欠失の最長; l_長さ++)
            {
                var (l_取る塩基, l_最多) = ((byte)0, 0UL);
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    p_道[p_長さ + l_長さ - 1] = l_塩基;
                    var l_回数 = Get_少数側の回数(p_道.AsSpan(p_長さ + l_長さ - l_k長, l_k長), Get_次の値(l_末尾, l_塩基, l_k長), p_索引, p_信頼の上限) ?? 0UL;
                    if (l_回数 > l_最多)
                    {
                        (l_取る塩基, l_最多) = (l_塩基, l_回数);
                    }
                }

                if (l_最多 < C_控えの下限)
                {
                    yield break;
                }

                p_道[p_長さ + l_長さ - 1] = l_取る塩基;
                l_末尾 = Get_次の値(l_末尾, l_取る塩基, l_k長);
                l_塩基群.Add(l_取る塩基);
                if (l_長さ >= 2)
                {
                    yield return ([.. l_塩基群], 0);
                }
            }
        }

        /// <summary>
        /// 先を見て選ぶ手を、本道の塩基と置換の順、または欠失と 1 塩基の挿入の順に並べる
        /// </summary>
        /// <param name="p_塩基列">本道 (塩基 ID)</param>
        /// <param name="p_位置">次の塩基に揃う本道の位置</param>
        /// <param name="p_Is挿入欠失">偽なら本道の塩基と置換、真なら欠失と 1 塩基の挿入</param>
        /// <returns>道に足す塩基と、本道の位置を進める数</returns>
        private static IEnumerable<(byte[] A_塩基群, int A_進み)> Get_手群(byte[] p_塩基列, int p_位置, bool p_Is挿入欠失)
        {
            var l_本道の塩基 = p_塩基列[p_位置];
            if (!p_Is挿入欠失)
            {
                yield return ([l_本道の塩基], 1);
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    if (l_塩基 != l_本道の塩基)
                    {
                        yield return ([l_塩基], 1);
                    }
                }

                yield break;
            }

            for (var l_長さ = 1; l_長さ <= C_挿入欠失の最長 && p_位置 + l_長さ < p_塩基列.Length; l_長さ++)
            {
                yield return ([p_塩基列[p_位置 + l_長さ]], 1 + l_長さ);
            }

            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                yield return ([l_塩基], 0);
            }
        }

        /// <summary>
        /// 道の k-mer の、索引での出現回数の中央値
        /// </summary>
        /// <param name="p_道">道</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_Is控え">控えの出現回数で見るか (偽なら信頼できる集合の出現回数)</param>
        /// <param name="p_信頼の上限">控えで見るとき、信頼できる k-mer でも出現回数がこれ以下なら控えと同じに数える</param>
        /// <returns>中央値</returns>
        private static double Get_中央値(string p_道, TrustedKmerIndex p_索引, bool p_Is控え, double p_信頼の上限)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_道);
            var l_回数 = new List<ulong>();
            両向きのkmer l_値 = default;
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                var l_kmer = l_塩基列.AsSpan(l_位置, l_k長);
                l_値 = l_位置 == 0 ? Get_値(l_kmer) : Get_次の値(l_値, l_kmer[^1], l_k長);
                l_回数.Add(p_Is控え ? Get_少数側の回数(l_kmer, l_値, p_索引, p_信頼の上限) ?? 0UL : Get_信頼の回数(l_kmer, l_値, p_索引));
            }

            l_回数.Sort();
            return l_回数.Count == 0 ? 0D : l_回数[l_回数.Count / 2];
        }

        /// <summary>
        /// 少数側の道の k-mer の出現回数 (控えの回数。信頼できる k-mer なら、出現回数が上限以下のときだけその回数)
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_値">その k-mer を詰めた値</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_信頼の上限">信頼できる k-mer を控えと同じに扱う出現回数の上限</param>
        /// <returns>回数 (上限を超える信頼できる k-mer なら null)</returns>
        private static ulong? Get_少数側の回数(Span<byte> p_kmer, 両向きのkmer p_値, TrustedKmerIndex p_索引, double p_信頼の上限)
        {
            if (!Is信頼(p_kmer, p_値, p_索引))
            {
                return Get_控えの回数(p_kmer, p_値, p_索引);
            }

            var l_回数 = Get_信頼の回数(p_kmer, p_値, p_索引);
            return l_回数 <= p_信頼の上限 ? l_回数 : null;
        }

        /// <summary>
        /// k-mer を詰めた値を作る
        /// </summary>
        /// <param name="p_kmer">k-mer (塩基 ID)</param>
        /// <returns>詰めた値 (C_ずらして引くkの上限 より長ければ使わないので空)</returns>
        private static 両向きのkmer Get_値(ReadOnlySpan<byte> p_kmer)
        {
            if (p_kmer.Length > C_ずらして引くkの上限)
            {
                return default;
            }

            var l_順 = TrustedKmerIndex.Get_パック_中(p_kmer);
            return new 両向きのkmer(l_順, TrustedKmerIndex.Get_逆相補_中(l_順, p_kmer.Length));
        }

        /// <summary>
        /// 後ろに 1 塩基進めた k-mer の、詰めた値を作る
        /// </summary>
        /// <param name="p_値">前の k-mer の値</param>
        /// <param name="p_塩基">足す塩基 (塩基 ID)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>詰めた値 (C_ずらして引くkの上限 より長ければ使わないので空)</returns>
        private static 両向きのkmer Get_次の値(両向きのkmer p_値, byte p_塩基, int p_k長)
        {
            return p_k長 > C_ずらして引くkの上限 ? default : p_値.Get_次(p_塩基 - 1, p_k長);
        }

        /// <summary>
        /// 信頼できる k-mer か
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_値">その k-mer を詰めた値</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>信頼できるなら真</returns>
        private static bool Is信頼(Span<byte> p_kmer, 両向きのkmer p_値, TrustedKmerIndex p_索引)
        {
            return p_kmer.Length > C_ずらして引くkの上限 ? p_索引.Haskmer(p_kmer) : p_索引.Haskmer_正規形(0, p_値.A_正規);
        }

        /// <summary>
        /// 信頼できる k-mer としての出現回数
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_値">その k-mer を詰めた値</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>回数 (なければ 0)</returns>
        private static ulong Get_信頼の回数(Span<byte> p_kmer, 両向きのkmer p_値, TrustedKmerIndex p_索引)
        {
            return p_kmer.Length > C_ずらして引くkの上限 ? p_索引.Get_カバレッジ(p_kmer) : p_索引.Get_カバレッジ_正規形(0, p_値.A_正規);
        }

        /// <summary>
        /// 控えの k-mer としての出現回数
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_値">その k-mer を詰めた値</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>回数 (なければ 0)</returns>
        private static ulong Get_控えの回数(Span<byte> p_kmer, 両向きのkmer p_値, TrustedKmerIndex p_索引)
        {
            return p_kmer.Length > C_ずらして引くkの上限 ? p_索引.Get_控えカバレッジ(p_kmer) : p_索引.Get_控えカバレッジ_正規形(0, p_値.A_正規);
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
        /// <param name="p_信頼の上限">信頼できる k-mer でも、出現回数がこれ以下なら控えと同じに数える</param>
        /// <param name="p_Has信頼">上限を超える信頼できる k-mer を含むか (含むなら別の所と繋がるので泡にならない)</param>
        /// <returns>数</returns>
        private static int Get_控えに出る数(string p_道, TrustedKmerIndex p_索引, double p_信頼の上限, out bool p_Has信頼)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_道);
            var l_数 = 0;
            両向きのkmer l_値 = default;
            p_Has信頼 = false;
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                var l_kmer = l_塩基列.AsSpan(l_位置, l_k長);
                l_値 = l_位置 == 0 ? Get_値(l_kmer) : Get_次の値(l_値, l_kmer[^1], l_k長);
                if (Get_少数側の回数(l_kmer, l_値, p_索引, p_信頼の上限) is not { } l_回数)
                {
                    p_Has信頼 = true;
                    return l_数;
                }

                if (l_回数 >= C_控えの下限)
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
            return (l_Is短い && BubblePopper.Isホモポリマーのずれ(p_本道, p_少数側)) || Is連続の長さだけ違う(p_本道, p_少数側) ? 泡の種類.ホモポリマー
                : l_Is短い && BubblePopper.Get_置換の数(p_本道, p_少数側) == 1 ? 泡の種類.置換
                : 泡の種類.その他;
        }

        /// <summary>
        /// 2 本の道が、C_ホモポリマーの最短 塩基以上の連続の長さだけ (2 から C_挿入欠失の最長 塩基) 違うか (続く違いを延ばした道は、
        /// 1 塩基の違いの泡と同じく、ホモポリマーの長さ違いとして判定する。ずれと見分けにくいので、割合の下限が上がる)
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>連続の長さだけ違うなら真</returns>
        internal static bool Is連続の長さだけ違う(string p_道1, string p_道2)
        {
            var (l_長い, l_短い) = p_道1.Length >= p_道2.Length ? (p_道1, p_道2) : (p_道2, p_道1);
            var l_差 = l_長い.Length - l_短い.Length;
            if (l_差 < 2 || l_差 > C_挿入欠失の最長)
            {
                return false;
            }

            var l_頭 = 0;
            while (l_頭 < l_短い.Length && l_長い[l_頭] == l_短い[l_頭])
            {
                l_頭++;
            }

            if (!string.Equals(l_長い[(l_頭 + l_差)..], l_短い[l_頭..], StringComparison.Ordinal))
            {
                return false;
            }

            // 長い側で除いた塩基がどれも同じで、それを含む長い側の連続が C_ホモポリマーの最短 以上
            var l_塩基 = l_長い[l_頭];
            if (l_長い.AsSpan(l_頭, l_差).ContainsAnyExcept(l_塩基))
            {
                return false;
            }

            var (l_左, l_右) = (l_頭, l_頭 + l_差);
            while (l_左 > 0 && l_長い[l_左 - 1] == l_塩基)
            {
                l_左--;
            }

            while (l_右 < l_長い.Length && l_長い[l_右] == l_塩基)
            {
                l_右++;
            }

            return l_右 - l_左 >= BubblePopper.C_ホモポリマーの最短;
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
        internal sealed record 候補(string A_本道, string A_少数側, 泡の種類 A_種類, string A_鍵, double A_割合)
        {
            /// <summary>
            /// 続く違いを足した道なら、少数側の道の中の違いの位置 (1 つの違いの道なら null)
            /// </summary>
            public IReadOnlyList<int>? A_違いの位置 { get; init; }
        }

        #endregion
    }
}
