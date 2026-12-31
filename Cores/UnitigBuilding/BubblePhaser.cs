using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 切ったまま残した本物の違いの泡を、元のリードの連鎖で株ごとにまとめ、多い株の道を通しで 1 本にする
    /// </summary>
    /// <remarks>
    /// 株が 3 割から 5 割ずつ混ざった試料 (インフルエンザの PR8 など) では、少数側の多い泡がいくつも切ったまま残り、分節が何本にも切れる。
    /// 入口と出口が 1 つずつの泡は、どちらの枝を通しても前後の配列が隣り合うことは確かなので、通しても別の場所を繋ぐ誤結合にはならない。
    /// ただし泡ごとに多い側を選ぶと、実在しない組み合わせになることがある (PR8 の分節 1 で、隣り合う 2 つの泡の多い側どうしを持つリードは 0 本だった)。
    /// そこで、隣り合う泡の枝を両方含む断片 (リード対) を数え、2 つの株にきれいに分かれる (組み換えの形がほとんどない) 泡どうしを相のブロックにまとめ、
    /// ブロックの中では同じ株の枝を選んで通す。もう一方の株の道はブロックの範囲を別の配列 (少数側) として残す (潰さず切る)。
    /// 連鎖の取れないブロックどうしの組み合わせは分からないので、通した少数側の割合の合計で mixture=possible を付ける (呼び出し側の規則)。
    /// 枝の長さの違う泡 (挿入・欠失) も、入口と出口が 1 つずつなら同じに扱う。深さが前後と合わない泡 (反復の写しの疑い) は切ったまま残す。多数側を通す書き方のときだけ使う。
    /// 泡と小さいもつれを通し、リードで切れ目を繋いだ後に残る、道の多いもつれと長いもつれは、リードより短い窓に分けて道ごとの支えを数え、最も支えのある道を通す。
    /// </remarks>
    internal static class BubblePhaser
    {
        #region 定数

        /// <summary>
        /// 枝を見分ける短い配列 (窓) の長さ (1 つの ulong に収まる長さ)
        /// </summary>
        public const int C_窓の長さ = 31;

        /// <summary>
        /// 隣り合う泡を連鎖とみるのに要る、両方の泡の枝を含む断片の数の下限
        /// </summary>
        public const int C_連鎖の最小断片数 = 10;

        /// <summary>
        /// 連鎖とみるのに要る、2 つの株の形 (対角の 2 つ) の断片の割合の下限 (残りは組み換えの形。逆転写や PCR の乗り換えで数 % は出る)
        /// </summary>
        public const double C_対角の割合の下限 = 0.9D;

        /// <summary>
        /// 対角の 2 つの形のそれぞれに要る断片の数の下限 (片方が 0 なら 2 つの株に分かれているとは言えない)
        /// </summary>
        public const int C_対角の各形の下限 = 3;

        /// <summary>
        /// 連鎖とみるのに要る、断片の位置 (窓がリードのどこに出たか) の種類の数の下限 (PCR の重複で少ない断片が水増しされるのを除ける)
        /// </summary>
        public const int C_位置の種類の下限 = 5;

        /// <summary>
        /// 連鎖とみるのに要る、向きごとの断片の数の下限 (片方の鎖の偏りで見かけの連鎖ができるのを除ける)
        /// </summary>
        public const int C_向きごとの下限 = 2;

        /// <summary>
        /// 泡を通すのに要る、どちらかの枝の窓を含む断片の数の下限
        /// </summary>
        public const int C_泡の最小断片数 = 10;

        /// <summary>
        /// 2 本の枝の深さの和の、前後の配列の浅いほうの深さに対する比の下限 (これより浅い泡は扱わない)
        /// </summary>
        public const double C_枝の和の比の下限 = 0.5D;

        /// <summary>
        /// 2 本の枝の深さの和の、前後の配列の深いほうの深さに対する比の上限 (これより深い泡は扱わない)
        /// </summary>
        /// <remarks>前後の深さどうしは比べない (インフルエンザの分節では、端に近いほど浅く、隣り合う配列で 2 倍以上違うことがある)</remarks>
        public const double C_枝の和の比の上限 = 1.6D;

        /// <summary>
        /// 前後の配列の深さを測るのに使う窓の数の上限 (長い配列は間隔を空けて拾う)
        /// </summary>
        public const int C_深さの窓の数 = 200;

        /// <summary>
        /// ブロックの少数側の株の割合がこれ以上なら、どちらの株が多いかは決まらないとみる (見出しに phase_tie=true)
        /// </summary>
        public const double C_同点の割合 = 0.4D;

        /// <summary>
        /// 位置の種類を数える上限 (これだけ集まれば数えるのをやめる)
        /// </summary>
        private const int C_位置の数の打ち切り = 64;

        /// <summary>
        /// 刈る浅い行き止まりの枝の、隣の道に対する深さの比の上限
        /// </summary>
        public const double C_浅い枝の比 = 0.1D;

        /// <summary>
        /// 浅い行き止まりの枝を刈って組み直す回数の上限
        /// </summary>
        public const int C_浅い枝の回数 = 3;

        /// <summary>
        /// 広いもつれと残ったバブルを、繰り返し通す回数の上限
        /// </summary>
        public const int C_残りを通す回数 = 5;

        /// <summary>
        /// 一度に並列に照合する断片の数
        /// </summary>
        private const int C_まとめる数 = 8_192;

        /// <summary>
        /// もつれの道の、入口から先に足す塩基の長さの上限 (k の倍数)
        /// </summary>
        public const int C_もつれの長さの倍率 = 3;

        /// <summary>
        /// もつれの道が通る配列の数の上限
        /// </summary>
        public const int C_もつれの配列の上限 = 6;

        /// <summary>
        /// もつれの道の数の上限 (これより多い道の絡みはほどかない)
        /// </summary>
        public const int C_もつれの道の上限 = 4;

        /// <summary>
        /// もつれの道の芯に、違いの前後に付ける塩基の数
        /// </summary>
        public const int C_芯の余白 = 10;

        /// <summary>
        /// 広げて探すもつれで、ほかの道の芯に含まれなくなるまで延ばす、芯の前後の塩基の数の上限
        /// </summary>
        public const int C_芯の余白の上限 = 40;

        /// <summary>
        /// 広げて探すもつれの道の、入口から先に足す塩基の長さの上限 (k の倍数)
        /// </summary>
        public const int C_広いもつれの長さの倍率 = 6;

        /// <summary>
        /// 広げて探すもつれの道が通る配列の数の上限
        /// </summary>
        public const int C_広いもつれの配列の上限 = 12;

        /// <summary>
        /// 広げて探すもつれの道の数の上限
        /// </summary>
        public const int C_広いもつれの道の上限 = 16;

        /// <summary>
        /// 芯か窓を丸ごと含むリードを数えるときの、長さの上限 (平均リード長に対する割合。長いほど、丸ごと含むリードが減る)
        /// </summary>
        public const double C_窓の割合 = 0.6D;

        /// <summary>
        /// 長い芯を分ける窓をずらす幅 (塩基)
        /// </summary>
        public const int C_窓のずらし = 10;

        /// <summary>
        /// 平均リード長を見積もるのに使うリード対の数
        /// </summary>
        private const int C_長さを見る対の数 = 10_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 切ったまま残した泡を相のブロックにまとめて通し、少数側の株の道を別の配列として残す記録に置き換える
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (通したら組み直したものに変わる)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (通さない枝の k-mer はここから消える)</param>
        /// <param name="p_深さ計">浅い行き止まりの枝の深さを元のリードで測るもの</param>
        /// <param name="p_変異群">本物の違いとみた泡 (通したものと切ったもの)</param>
        /// <param name="p_ライブラリ群">間引く前のリードのライブラリ (順リードと逆リード、シングルエンドは逆リードが空)</param>
        /// <param name="p_数えられない泡">渡せば、枝を見分ける窓がほかの配列にもあって数えられなかった泡の、枝 (正規向き) をここに足す</param>
        /// <returns>泡の記録 (ブロックにまとめた泡は、ブロックごとに通した記録 1 つに置き換わる)</returns>
        public static List<変異の泡> Get_相で通した変異(ref List<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, List<変異の泡> p_変異群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, HashSet<string>? p_数えられない泡 = null)
        {
            var l_k長 = p_索引.A_k長;
            if (p_ライブラリ群.Count == 0 || l_k長 < C_窓の長さ)
            {
                return p_変異群;
            }

            V_刈る_浅い行き止まり(ref p_unitig群, p_索引, p_深さ計, p_変異群);
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, l_k長);
            var l_もつれ群 = Get_もつれ群(p_unitig群, l_始まり, l_k長, もつれの上限.C_今まで);
            // もつれの中の泡は、もつれとしてまとめて扱う
            HashSet<string> l_もつれの中 = new(l_もつれ群.SelectMany(static x => x.A_中の配列), StringComparer.Ordinal);
            var l_泡群 = Get_泡群(p_変異群, l_始まり, l_k長).Where(x => !l_もつれの中.Contains(UnitigBuilder.Get_正規向き(x.A_記録.A_多数側の道))).Select((x, i) => x with { A_泡番号 = i }).ToList();
            if (l_泡群.Count == 0 && l_もつれ群.Count == 0)
            {
                return p_変異群;
            }

            var l_鎖群 = Get_泡の鎖(l_泡群);
            var l_鍵 = Get_窓の表(l_泡群, l_鎖群, p_unitig群);
            foreach (var l_泡 in l_泡群.Where(x => !l_鍵.Has両方の枝の窓(x.A_泡番号)))
            {
                p_数えられない泡?.UnionWith([UnitigBuilder.Get_正規向き(l_泡.Get_枝(0)), UnitigBuilder.Get_正規向き(l_泡.Get_枝(1)),]);
            }

            var l_数え = Get_数え(l_鍵, l_泡群.Count, l_鎖群, l_もつれ群, p_ライブラリ群);
            var l_ブロック群 = Get_ブロック群(l_泡群, l_鎖群, l_数え);
            var l_ほどいたもつれ = Get_ほどいたもつれ(l_もつれ群, l_数え);
            if (l_ブロック群.Count == 0 && l_ほどいたもつれ.Count == 0)
            {
                return p_変異群;
            }

            // ブロックの最初の泡の所に、ブロックの記録を置く (並びを変えない)。もつれの記録は後ろに足す
            Dictionary<int, 変異の泡> l_置き換え = [];
            HashSet<int> l_消す = [];
            List<変異の泡> l_もつれの記録 = [];
            var l_ブロック番号 = 0;
            foreach (var (l_もつれ, l_通す道の番号, l_道ごとの数) in l_ほどいたもつれ)
            {
                l_ブロック番号++;
                var l_合計 = l_道ごとの数.Sum();
                var l_Is同点 = l_道ごとの数.Where((_, i) => i != l_通す道の番号).DefaultIfEmpty(0).Max() >= C_同点の割合 * l_合計;
                foreach (var l_配列 in l_もつれ.A_中の配列.Except(l_もつれ.A_道群[l_通す道の番号].A_中の配列, StringComparer.Ordinal))
                {
                    TipClipper.V_除去_枝(p_索引, l_配列);
                }

                for (var l_道 = 0; l_道 < l_もつれ.A_道群.Count; l_道++)
                {
                    if (l_道 != l_通す道の番号 && l_道ごとの数[l_道] >= C_対角の各形の下限)
                    {
                        l_もつれの記録.Add(new 変異の泡(l_もつれ.A_道群[l_通す道の番号].A_配列, l_もつれ.A_道群[l_道].A_配列, 泡の種類.その他, l_道ごとの数[l_通す道の番号], l_道ごとの数[l_道], A_Is通した: true) { A_相のブロック = l_ブロック番号, A_Is同点 = l_Is同点 });
                    }
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 相のブロック {l_ブロック番号}: 道 {l_もつれ.A_道群.Count} 本のもつれを、道ごとの断片 {string.Join('/', l_道ごとの数)} で多い道に通した (長さ {l_もつれ.A_道群[l_通す道の番号].A_配列.Length}{(l_Is同点 ? ", 同点" : string.Empty)})"));
            }

            foreach (var l_ブロック in l_ブロック群)
            {
                l_ブロック番号++;
                var l_通す道 = Get_ブロックの道(l_ブロック, l_ブロック.A_通す株, l_k長);
                var l_残す道 = Get_ブロックの道(l_ブロック, 1 - l_ブロック.A_通す株, l_k長);
                foreach (var l_要素 in l_ブロック.A_要素群)
                {
                    TipClipper.V_除去_枝(p_索引, l_要素.Get_枝(1 - l_要素.A_株の枝[l_ブロック.A_通す株]));
                    _ = l_消す.Add(l_要素.A_泡.A_元の番号);
                }

                var l_種類 = l_ブロック.A_要素群.Count == 1 ? l_ブロック.A_要素群[0].A_泡.A_記録.A_種類 : 泡の種類.その他;
                var l_記録 = new 変異の泡(l_通す道, l_残す道, l_種類, l_ブロック.A_通す数, l_ブロック.A_残す数, A_Is通した: true) { A_相のブロック = l_ブロック番号, A_Is同点 = l_ブロック.A_Is同点 };
                l_置き換え[l_ブロック.A_要素群.Min(static x => x.A_泡.A_元の番号)] = l_記録;
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 相のブロック {l_ブロック番号}: バブル {l_ブロック.A_要素群.Count} 個を連鎖で 1 本に通した (長さ {l_通す道.Length}, 通した株 {l_ブロック.A_通す数:F0}, 残した株 {l_ブロック.A_残す数:F0}, 割合 {l_記録.A_割合:F3}{(l_ブロック.A_Is同点 ? ", 同点" : string.Empty)})"));
            }

            List<変異の泡> l_結果 = [];
            for (var l_番 = 0; l_番 < p_変異群.Count; l_番++)
            {
                if (l_置き換え.TryGetValue(l_番, out var l_記録))
                {
                    l_結果.Add(l_記録);
                }
                else if (!l_消す.Contains(l_番))
                {
                    l_結果.Add(p_変異群[l_番]);
                }
            }

            l_結果.AddRange(l_もつれの記録);

            p_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            return l_結果;
        }

        /// <summary>
        /// リードで切れ目を繋いだ後に残る、広いもつれと、まだ記録のないバブルを、通す所がなくなるまで繰り返し通す
        /// </summary>
        /// <remarks>隣を通すと、短かった入口や出口が延び、もつれが閉じたりバブルになったりするので、1 回では通し切れない (LdNPV で起きた)</remarks>
        /// <param name="p_unitig群">リードで切れ目を繋いだ後の unitig 群 (通したら変わる)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_変異群">泡の記録</param>
        /// <param name="p_ライブラリ群">間引く前のリードのライブラリ</param>
        /// <param name="p_数えられない泡">単純な泡のうち、広いもつれとして扱うものの枝 (正規向き)</param>
        /// <param name="p_枝の長さの倍率">扱うバブルの枝の長さの上限 (k の倍数)</param>
        /// <returns>泡の記録 (通したものを足す)</returns>
        public static List<変異の泡> Get_残りを通した変異(ref List<string> p_unitig群, int p_k長, OriginalDepthMeter p_深さ計, List<変異の泡> p_変異群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, HashSet<string> p_数えられない泡, int p_枝の長さの倍率 = BubblePopper.C_その他の泡の長さの倍率)
        {
            for (var l_回 = 0; l_回 < C_残りを通す回数; l_回++)
            {
                var l_前の数 = p_unitig群.Count;
                p_変異群 = Get_広いもつれを通した変異(ref p_unitig群, p_k長, p_深さ計, p_変異群, p_ライブラリ群, p_数えられない泡);
                p_変異群 = Get_残った泡を通した変異(ref p_unitig群, p_k長, p_深さ計, p_変異群, p_ライブラリ群, p_枝の長さの倍率);
                if (p_unitig群.Count == l_前の数)
                {
                    break;
                }
            }

            return p_変異群;
        }

        /// <summary>
        /// 小さいもつれの決まりから外れた、道の多いもつれ・長いもつれ・数えられなかった泡を、道ごとの支えを数えて通す
        /// </summary>
        /// <remarks>
        /// 入口と出口が 1 つずつなので、どの道を通しても別の場所は繋がない。違う所がリードより長いと、道を丸ごと含むリードがない。
        /// そこで、k より長い窓をずらして並べ、窓ごとの断片の最も少ない数を道の支えとする。窓より離れた違いどうしの組み合わせは確かめられない
        /// (連鎖の取れないブロックどうしと同じ)。
        /// リードで切れ目を繋いだ後に残ったものだけを扱う。先に通すと、リードで繋いで本体に書けていた少数派の株が、多数派の道に置き換わる (HIV-1 で起きた)。
        /// リードで繋いだ所は k-mer のグラフに戻せないので、組み上げた配列の上で繋ぐ。
        /// 入口と出口は、リードで切れ目を繋ぐときと同じ長さ以上のものに限る (宿主などの短い断片どうしを延ばさないため)。
        /// </remarks>
        /// <param name="p_unitig群">リードで切れ目を繋いだ後の unitig 群 (通したら変わる)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_変異群">泡の記録</param>
        /// <param name="p_ライブラリ群">間引く前のリードのライブラリ</param>
        /// <param name="p_数えられない泡">単純な泡のうち、ここで扱うものの枝 (正規向き)</param>
        /// <returns>泡の記録 (通したものを足す)</returns>
        public static List<変異の泡> Get_広いもつれを通した変異(ref List<string> p_unitig群, int p_k長, OriginalDepthMeter p_深さ計, List<変異の泡> p_変異群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, HashSet<string> p_数えられない泡)
        {
            if (p_ライブラリ群.Count == 0 || p_k長 < C_窓の長さ)
            {
                return p_変異群;
            }

            var l_k長 = p_k長;
            var l_もつれ群 = Get_もつれ群(p_unitig群, TipClipper.Get_始まりの表(p_unitig群, l_k長), l_k長, もつれの上限.C_広い)
                .Where(x => Math.Min(x.A_入口.Length, x.A_出口.Length) >= SpanningReadJoiner.C_長さの倍数 * l_k長)
                .Where(x => !x.Is単純な泡 || (x.A_道群.Any(y => p_数えられない泡.Contains(UnitigBuilder.Get_正規向き(y.A_配列))) && Is泡の深さが合う(x, p_深さ計)))
                .ToList();
            if (l_もつれ群.Count == 0)
            {
                return p_変異群;
            }

            var l_平均リード長 = FastqReader.Get_全ペア塩基列(p_ライブラリ群).Take(C_長さを見る対の数).SelectMany(static x => new[] { x.A_順リード.Length, x.A_逆リード.Length, }).Where(static x => x > 0).DefaultIfEmpty(0).Average();
            var l_窓群 = l_もつれ群.Select(x => Get_道ごとの窓(x, l_平均リード長, l_k長)).ToList();
            var l_数 = Get_窓ごとの断片数([.. l_窓群.SelectMany(static x => x).SelectMany(static x => x).Distinct(StringComparer.Ordinal)], p_ライブラリ群);
            var l_ブロック番号 = p_変異群.Select(static x => x.A_相のブロック).DefaultIfEmpty(0).Max();
            List<変異の泡> l_記録群 = [];
            HashSet<string> l_使った配列 = new(StringComparer.Ordinal);
            HashSet<string> l_通した泡 = new(StringComparer.Ordinal);
            var l_今の配列 = p_unitig群.GroupBy(UnitigBuilder.Get_正規向き, StringComparer.Ordinal).Where(static x => x.Count() == 1).ToDictionary(static x => x.Key, static x => x.First(), StringComparer.Ordinal);
            // もつれの中に別のもつれがあれば、外側を先に通す
            foreach (var l_番 in Enumerable.Range(0, l_もつれ群.Count).OrderByDescending(x => l_もつれ群[x].A_中の配列.Count).ThenBy(static x => x))
            {
                var l_もつれ = l_もつれ群[l_番];
                if (l_窓群[l_番].Count == 0 || l_もつれ.A_中の配列.Append(UnitigBuilder.Get_正規向き(l_もつれ.A_入口)).Append(UnitigBuilder.Get_正規向き(l_もつれ.A_出口)).Any(x => l_使った配列.Contains(x) || !l_今の配列.ContainsKey(x)))
                {
                    continue;
                }

                var l_支え = l_窓群[l_番].Select(x => x.Min(y => l_数[y])).ToArray();
                if (l_窓群[l_番].All(static x => x.Count == 1))
                {
                    l_支え = Get_長さで補正した数(l_支え, [.. l_窓群[l_番].Select(static x => x[0].Length)], l_平均リード長);
                }

                var l_通す = Array.IndexOf(l_支え, l_支え.Max());
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 広いもつれ (道 {l_支え.Length} 本、長さ {l_もつれ.A_道群[l_通す].A_配列.Length}、窓 {l_窓群[l_番][l_通す].Count} 個 x {l_窓群[l_番][l_通す][0].Length} bp) の道ごとの支え {string.Join('/', l_支え)}"));
                if (l_支え[l_通す] < C_泡の最小断片数)
                {
                    continue;
                }

                l_ブロック番号++;
                l_使った配列.UnionWith(l_もつれ.A_中の配列);
                V_繋ぐ(l_今の配列, l_もつれ.A_入口, l_もつれ.A_道群[l_通す].A_配列, l_もつれ.A_出口, l_k長);
                if (l_もつれ.Is単純な泡)
                {
                    l_通した泡.UnionWith(l_もつれ.A_中の配列);
                }

                // 窓に分けて数えた道は、窓の組み合わせだけが違うものがいくつもできるので、まだ書いていない窓を持つ道だけを少数側にする
                HashSet<string> l_書いた窓 = new(l_窓群[l_番][l_通す], StringComparer.Ordinal);
                var l_Is同点 = l_支え.Where((_, i) => i != l_通す).Max() >= C_同点の割合 * l_支え.Sum();
                foreach (var l_道 in Enumerable.Range(0, l_支え.Length).Where(x => x != l_通す && l_支え[x] >= C_対角の各形の下限).OrderByDescending(x => l_支え[x]).ThenBy(static x => x))
                {
                    if (l_窓群[l_番][l_道].All(l_書いた窓.Contains))
                    {
                        continue;
                    }

                    l_書いた窓.UnionWith(l_窓群[l_番][l_道]);
                    l_記録群.Add(new 変異の泡(l_もつれ.A_道群[l_通す].A_配列, l_もつれ.A_道群[l_道].A_配列, 泡の種類.その他, l_支え[l_通す], l_支え[l_道], A_Is通した: true) { A_相のブロック = l_ブロック番号, A_Is同点 = l_Is同点 });
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 相のブロック {l_ブロック番号}: 道 {l_支え.Length} 本の広いもつれを、支えの断片 {l_支え[l_通す]} の道に通した (長さ {l_もつれ.A_道群[l_通す].A_配列.Length}{(l_Is同点 ? ", 同点" : string.Empty)})"));
            }

            if (l_使った配列.Count == 0)
            {
                return p_変異群;
            }

            // 繋いだ配列は、元の入口と出口のどれから引いても同じものになる。通さなかった道と枝は除く
            p_unitig群 = [.. p_unitig群.Where(x => !l_使った配列.Contains(UnitigBuilder.Get_正規向き(x))).Select(x => l_今の配列.TryGetValue(UnitigBuilder.Get_正規向き(x), out var l_配列) ? l_配列 : x).DistinctBy(static x => x, ReferenceEqualityComparer.Instance).Order(StringComparer.Ordinal)];
            return [.. p_変異群.Where(x => x.A_Is通した || !l_通した泡.Contains(UnitigBuilder.Get_正規向き(x.A_多数側の道))), .. l_記録群];
        }

        /// <summary>
        /// まだ記録のないバブル (浅くて本物の違いか決められないものと、枝を刈ったり隣を通したりした後で初めてバブルになったもの) を、相のブロックと同じ決まりで通し、少数側を別の配列として残す記録を足す
        /// </summary>
        /// <remarks>
        /// 入口と出口が 1 つずつなので、どちらの枝を通しても別の場所は繋がない。
        /// リードで切れ目を繋いだ後に扱う。先に通すと、リードで繋ぐ所の塩基が少数派から多数派に変わり、少数派の配列がどこにも残らなくなる (ChinNPV を 25 倍に間引いたデータで起きた)。
        /// 前後のどれかが、リードで切れ目を繋ぐときと同じ長さ以上のものに限る (宿主などの短い断片どうしを延ばさないため)。
        /// リードで繋いだ所は k-mer のグラフに戻せないので、組み上げた配列の上で繋ぐ。決まりから外れたバブルは、記録せず切ったまま残す。
        /// </remarks>
        /// <param name="p_unitig群">リードで切れ目を繋いだ後の unitig 群 (通したら変わる)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_変異群">泡の記録</param>
        /// <param name="p_ライブラリ群">間引く前のリードのライブラリ</param>
        /// <param name="p_枝の長さの倍率">扱うバブルの枝の長さの上限 (k の倍数)</param>
        /// <returns>泡の記録 (通したものを足す)</returns>
        public static List<変異の泡> Get_残った泡を通した変異(ref List<string> p_unitig群, int p_k長, OriginalDepthMeter p_深さ計, List<変異の泡> p_変異群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_枝の長さの倍率 = BubblePopper.C_その他の泡の長さの倍率)
        {
            if (p_ライブラリ群.Count == 0 || p_k長 < C_窓の長さ)
            {
                return p_変異群;
            }

            var l_泡群 = Get_泡群(Get_記録のない泡(p_unitig群, p_k長, p_深さ計, p_変異群, p_枝の長さの倍率), TipClipper.Get_始まりの表(p_unitig群, p_k長), p_k長);
            if (l_泡群.Count == 0)
            {
                return p_変異群;
            }

            var l_鎖群 = Get_泡の鎖(l_泡群);
            var l_ブロック群 = Get_ブロック群(l_泡群, l_鎖群, Get_数え(Get_窓の表(l_泡群, l_鎖群, p_unitig群), l_泡群.Count, l_鎖群, [], p_ライブラリ群));
            var l_ブロック番号 = p_変異群.Select(static x => x.A_相のブロック).DefaultIfEmpty(0).Max() ?? 0;
            List<変異の泡> l_記録群 = [];
            HashSet<string> l_使った配列 = new(StringComparer.Ordinal);
            var l_今の配列 = p_unitig群.GroupBy(UnitigBuilder.Get_正規向き, StringComparer.Ordinal).Where(static x => x.Count() == 1).ToDictionary(static x => x.Key, static x => x.First(), StringComparer.Ordinal);
            // 通して長くなった配列の隣は通せるようになるので、変わらなくなるまで見直す
            var l_待ち = l_ブロック群.ToList();
            for (var l_番 = 0; l_番 < l_待ち.Count;)
            {
                var l_ブロック = l_待ち[l_番];
                List<string> l_枝群 = [.. l_ブロック.A_要素群.SelectMany(static x => new[] { UnitigBuilder.Get_正規向き(x.Get_枝(0)), UnitigBuilder.Get_正規向き(x.Get_枝(1)), })];
                List<string> l_前後 = [.. l_ブロック.A_要素群.SelectMany(static x => new[] { UnitigBuilder.Get_正規向き(x.A_泡.A_入口), UnitigBuilder.Get_正規向き(x.A_泡.A_出口), })];
                if (l_枝群.Any(l_使った配列.Contains) || l_枝群.Concat(l_前後).Any(x => !l_今の配列.ContainsKey(x)))
                {
                    l_待ち.RemoveAt(l_番);
                    continue;
                }

                if (l_前後.Max(x => l_今の配列[x].Length) < SpanningReadJoiner.C_長さの倍数 * p_k長)
                {
                    l_番++;
                    continue;
                }

                l_待ち.RemoveAt(l_番);
                l_番 = 0;
                l_ブロック番号++;
                l_使った配列.UnionWith(l_枝群);
                foreach (var l_要素 in l_ブロック.A_要素群)
                {
                    var l_道 = l_要素.A_泡.Get_枝(l_要素.A_株の枝[l_ブロック.A_通す株]);
                    V_繋ぐ(l_今の配列, l_要素.A_泡.A_入口, l_道, l_要素.A_泡.A_出口, p_k長);
                }

                var l_種類 = l_ブロック.A_要素群.Count == 1 ? l_ブロック.A_要素群[0].A_泡.A_記録.A_種類 : 泡の種類.その他;
                var l_記録 = new 変異の泡(Get_ブロックの道(l_ブロック, l_ブロック.A_通す株, p_k長), Get_ブロックの道(l_ブロック, 1 - l_ブロック.A_通す株, p_k長), l_種類, l_ブロック.A_通す数, l_ブロック.A_残す数, A_Is通した: true) { A_相のブロック = l_ブロック番号, A_Is同点 = l_ブロック.A_Is同点, A_Is根拠が薄い = l_ブロック.A_要素群.Any(static x => x.A_泡.A_記録.A_Is根拠が薄い) };
                l_記録群.Add(l_記録);
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 相のブロック {l_ブロック番号}: 残ったバブル {l_ブロック.A_要素群.Count} 個を 1 本に通した (長さ {l_記録.A_多数側の道.Length}, 通した株 {l_ブロック.A_通す数:F0}, 残した株 {l_ブロック.A_残す数:F0}, 割合 {l_記録.A_割合:F3}{(l_ブロック.A_Is同点 ? ", 同点" : string.Empty)}{(l_記録.A_Is根拠が薄い ? ", 根拠が薄い" : string.Empty)})"));
            }

            if (l_記録群.Count == 0)
            {
                return p_変異群;
            }

            p_unitig群 = [.. p_unitig群.Where(x => !l_使った配列.Contains(UnitigBuilder.Get_正規向き(x))).Select(x => l_今の配列.TryGetValue(UnitigBuilder.Get_正規向き(x), out var l_配列) ? l_配列 : x).DistinctBy(static x => x, ReferenceEqualityComparer.Instance).Order(StringComparer.Ordinal)];
            return [.. p_変異群, .. l_記録群];
        }

        /// <summary>
        /// 断片の数えから、隣り合う 2 つの泡が 2 つの株にきれいに分かれているかを決める
        /// </summary>
        /// <param name="p_形ごとの数">[前の泡の枝, 次の泡の枝] ごとの断片の数</param>
        /// <param name="p_位置の種類">断片の位置の種類の数</param>
        /// <param name="p_順の数">順向きの断片の数</param>
        /// <param name="p_逆の数">逆向きの断片の数</param>
        /// <returns>連鎖なら、枝の番号が入れ替わるか (真なら前の枝 0 と次の枝 1 が同じ株)、連鎖でなければ null</returns>
        public static bool? Get_連鎖(int[,] p_形ごとの数, int p_位置の種類, int p_順の数, int p_逆の数)
        {
            var l_同じ = p_形ごとの数[0, 0] + p_形ごとの数[1, 1];
            var l_入れ替わり = p_形ごとの数[0, 1] + p_形ごとの数[1, 0];
            var l_合計 = l_同じ + l_入れ替わり;
            if (l_合計 < C_連鎖の最小断片数 || p_位置の種類 < C_位置の種類の下限 || p_順の数 < C_向きごとの下限 || p_逆の数 < C_向きごとの下限)
            {
                return null;
            }

            var l_Is入れ替わり = l_入れ替わり > l_同じ;
            var (l_形1, l_形2) = l_Is入れ替わり ? (p_形ごとの数[0, 1], p_形ごとの数[1, 0]) : (p_形ごとの数[0, 0], p_形ごとの数[1, 1]);
            return (l_形1 + l_形2) >= C_対角の割合の下限 * l_合計 && l_形1 >= C_対角の各形の下限 && l_形2 >= C_対角の各形の下限 ? l_Is入れ替わり : null;
        }

        /// <summary>
        /// 泡の枝の深さの和と前後の配列の深さが合うか (合わなければ反復の写しや深さのむらの疑いで扱わない)
        /// </summary>
        /// <param name="p_枝の和">2 本の枝の窓を含む断片の数の和</param>
        /// <param name="p_入口の深さ">泡の前の配列の深さ (測れなければ null)</param>
        /// <param name="p_出口の深さ">泡の後の配列の深さ (測れなければ null)</param>
        /// <returns>合えば真</returns>
        public static bool Is深さが合う(double p_枝の和, double? p_入口の深さ, double? p_出口の深さ)
        {
            if (p_枝の和 < C_泡の最小断片数)
            {
                return false;
            }

            double[] l_前後 = [.. new[] { p_入口の深さ, p_出口の深さ }.Where(static x => x is > 0D).Select(static x => x!.Value)];
            if (l_前後.Length == 0)
            {
                return false;
            }

            return p_枝の和 >= C_枝の和の比の下限 * l_前後.Min() && p_枝の和 <= C_枝の和の比の上限 * l_前後.Max();
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 入口の配列と出口の配列を、通す道で 1 本に繋ぐ
        /// </summary>
        /// <param name="p_今の配列">元の配列 (正規向き) → それを含む今の配列 (ここが変わる)</param>
        /// <param name="p_入口">入口の配列 (向きつき)</param>
        /// <param name="p_道">道 (入口の末尾 k-1 塩基から出口の先頭 k-1 塩基まで)</param>
        /// <param name="p_出口">出口の配列 (向きつき)</param>
        /// <param name="p_k長">k 長</param>
        private static void V_繋ぐ(Dictionary<string, string> p_今の配列, string p_入口, string p_道, string p_出口, int p_k長)
        {
            var (l_前, l_後) = (p_今の配列[UnitigBuilder.Get_正規向き(p_入口)], p_今の配列[UnitigBuilder.Get_正規向き(p_出口)]);
            var l_前の向き = l_前.EndsWith(p_入口, StringComparison.Ordinal) ? l_前 : Util.V_逆相補(l_前);
            var l_後の向き = l_後.StartsWith(p_出口, StringComparison.Ordinal) ? l_後 : Util.V_逆相補(l_後);
            // 同じ配列の両端なら、端の k-1 塩基が重なる環になる
            var l_繋いだ = UnitigBuilder.Get_正規向き(ReferenceEquals(l_前, l_後) ? l_前の向き + p_道[(p_k長 - 1)..] : l_前の向き + p_道[(p_k長 - 1)..] + l_後の向き[(p_k長 - 1)..]);
            foreach (var l_鍵 in p_今の配列.Where(x => ReferenceEquals(x.Value, l_前) || ReferenceEquals(x.Value, l_後)).Select(static x => x.Key).ToList())
            {
                p_今の配列[l_鍵] = l_繋いだ;
            }
        }

        /// <summary>
        /// 単純な泡の 2 本の枝の深さの和が、前後の配列の深さと合うか (合わなければ反復の写しの疑い)
        /// </summary>
        /// <param name="p_もつれ">単純な泡</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <returns>合えば真</returns>
        private static bool Is泡の深さが合う(もつれ p_もつれ, OriginalDepthMeter p_深さ計)
        {
            var l_深さ = p_深さ計.Get_深さ群([p_もつれ.A_道群[0].A_配列, p_もつれ.A_道群[1].A_配列, p_もつれ.A_入口[^Math.Min(p_もつれ.A_入口.Length, C_深さの窓の数)..], p_もつれ.A_出口[..Math.Min(p_もつれ.A_出口.Length, C_深さの窓の数)],]);
            return Is深さが合う(l_深さ[0].A_合計 + l_深さ[1].A_合計, l_深さ[2].A_合計, l_深さ[3].A_合計);
        }

        /// <summary>
        /// もつれの道ごとに、丸ごと含む断片を数える配列 (芯がリードに収まれば芯だけ、長ければずらして並べた窓) を作る
        /// </summary>
        /// <param name="p_もつれ">もつれ</param>
        /// <param name="p_平均リード長">平均リード長</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>道ごとの配列 (リードが短くて k より長い窓が取れなければ空)</returns>
        private static List<List<string>> Get_道ごとの窓(もつれ p_もつれ, double p_平均リード長, int p_k長)
        {
            var l_芯群 = Enumerable.Range(0, p_もつれ.A_道群.Count).Select(p_もつれ.Get_芯の範囲).ToList();
            var l_窓長 = (int)(C_窓の割合 * p_平均リード長);
            if (l_芯群.Max(static x => x.A_終わり - x.A_始まり) <= l_窓長)
            {
                return [.. l_芯群.Select((x, i) => new List<string> { p_もつれ.A_道群[i].A_配列[x.A_始まり..x.A_終わり], })];
            }

            if (l_窓長 < p_k長 + C_窓のずらし)
            {
                return [];
            }

            // 芯が窓より短い道は、入口と出口の配列も使って窓の長さまで広げる
            var l_前 = p_もつれ.A_入口[..^(p_k長 - 1)];
            l_前 = l_前[^Math.Min(l_前.Length, l_窓長)..];
            var l_後 = p_もつれ.A_出口[(p_k長 - 1)..];
            l_後 = l_後[..Math.Min(l_後.Length, l_窓長)];
            List<List<string>> l_結果 = [];
            for (var l_道 = 0; l_道 < l_芯群.Count; l_道++)
            {
                var l_配列 = l_前 + p_もつれ.A_道群[l_道].A_配列 + l_後;
                var (l_始まり, l_終わり) = (l_芯群[l_道].A_始まり + l_前.Length, l_芯群[l_道].A_終わり + l_前.Length);
                if (l_終わり - l_始まり < l_窓長)
                {
                    l_始まり = Math.Max(0, Math.Min(l_始まり - ((l_窓長 - (l_終わり - l_始まり)) / 2), l_配列.Length - l_窓長));
                    l_終わり = Math.Min(l_配列.Length, l_始まり + l_窓長);
                }

                List<string> l_窓群 = [];
                for (var l_位置 = l_始まり; l_位置 + l_窓長 < l_終わり; l_位置 += C_窓のずらし)
                {
                    l_窓群.Add(l_配列.Substring(l_位置, l_窓長));
                }

                l_窓群.Add(l_配列[Math.Max(0, l_終わり - l_窓長)..l_終わり]);
                l_結果.Add(l_窓群);
            }

            // 前後を延ばしてやっと見分けられた道は、窓に分けるとまた見分けられなくなることがある。ある道の窓がどれも別の道にもあれば、支えを比べられない
            if (p_もつれ.A_余白 > C_芯の余白)
            {
                var l_全体群 = p_もつれ.A_道群.Select(x => l_前 + x.A_配列 + l_後).ToList();
                if (l_結果.Where((x, i) => l_全体群.Where((_, j) => j != i).Any(y => x.All(z => y.Contains(z, StringComparison.Ordinal)))).Any())
                {
                    return [];
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 元のリードを 1 回読み、配列ごとに、それを丸ごと含む断片 (リード対) を数える
        /// </summary>
        /// <param name="p_配列群">探す配列 (C_窓の長さ 以上)</param>
        /// <param name="p_ライブラリ群">ライブラリ</param>
        /// <returns>配列 → 断片の数</returns>
        private static Dictionary<string, int> Get_窓ごとの断片数(List<string> p_配列群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            Dictionary<ulong, List<(int A_番, string A_配列)>> l_頭 = new(KmerComparer.S_共通);
            for (var l_番 = 0; l_番 < p_配列群.Count; l_番++)
            {
                foreach (var l_向き in new[] { p_配列群[l_番], Util.V_逆相補(p_配列群[l_番]), })
                {
                    if (ReadStartCounter.Get_詰めた値(l_向き, 0, C_窓の長さ) is { } l_値)
                    {
                        if (!l_頭.TryGetValue(l_値, out var l_一覧))
                        {
                            l_一覧 = [];
                            l_頭[l_値] = l_一覧;
                        }

                        l_一覧.Add((l_番, l_向き));
                    }
                }
            }

            var l_数 = new int[p_配列群.Count];
            var l_覆い = ulong.MaxValue >> ((sizeof(ulong) * 8) - (2 * C_窓の長さ));
            foreach (var l_束 in FastqReader.Get_全ペア塩基列(p_ライブラリ群).Chunk(C_まとめる数))
            {
                _ = Parallel.ForEach(l_束, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, x =>
                {
                    HashSet<int>? l_当たり = null;
                    V_探す(x.A_順リード, ref l_当たり);
                    V_探す(x.A_逆リード, ref l_当たり);
                    foreach (var l_番 in l_当たり ?? [])
                    {
                        _ = Interlocked.Increment(ref l_数[l_番]);
                    }
                });
            }

            return p_配列群.Zip(l_数).ToDictionary(static x => x.First, static x => x.Second, StringComparer.Ordinal);

            void V_探す(string p_リード, ref HashSet<int>? p_当たり)
            {
                var l_値 = 0UL;
                var l_続いた数 = 0;
                for (var l_位置 = 0; l_位置 < p_リード.Length; l_位置++)
                {
                    var l_ID = Util.Get_塩基ID(p_リード[l_位置]);
                    if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        l_続いた数 = 0;
                        continue;
                    }

                    l_値 = ((l_値 << 2) | (uint)(l_ID - 1)) & l_覆い;
                    if (++l_続いた数 < C_窓の長さ || !l_頭.TryGetValue(l_値, out var l_一覧))
                    {
                        continue;
                    }

                    var l_開始 = l_位置 - C_窓の長さ + 1;
                    foreach (var (l_番, l_配列) in l_一覧)
                    {
                        if (l_開始 + l_配列.Length <= p_リード.Length && p_リード.AsSpan(l_開始, l_配列.Length).SequenceEqual(l_配列))
                        {
                            _ = (p_当たり ??= []).Add(l_番);
                        }
                    }
                }
            }
        }

        /// <summary>
        /// 分岐点から出て 2k-1 塩基以内で行き止まり、元のリードの深さが隣の道の C_浅い枝の比 以下の枝と、本物の違いとみなかった泡のそのくらい浅い側を刈る
        /// </summary>
        /// <remarks>
        /// 読み誤りの枝の刈り方 (TipClipper) は、配列が本道に近い枝だけを刈るので、配列の違う浅い枝 (リードの継ぎ目の作り物など) が残り、
        /// そこで分節が切れる (phi6 の SRR30985659 で、L の分節が 1-5% の深さの短い枝で 4 本に切れていた)。
        /// 行き止まる枝を刈っても、残る繋がりは前から 1 本しかないので、別の場所を繋ぐことにはならない。
        /// 隣の道が枝より先まで続くものに限る (分節やゲノムの端を削らない)。
        /// </remarks>
        /// <param name="p_unitig群">unitig 群 (刈ったら組み直したものに変わる)</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_変異群">本物の違いとみた泡 (その枝は浅くても潰さない)</param>
        private static void V_刈る_浅い行き止まり(ref List<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, List<変異の泡> p_変異群)
        {
            HashSet<string> l_変異の枝 = new(p_変異群.SelectMany(static x => new[] { x.A_多数側の道, x.A_少数側の道 }).Select(UnitigBuilder.Get_正規向き), StringComparer.Ordinal);
            var l_k長 = p_索引.A_k長;
            var l_刈った数 = 0;
            for (var l_回 = 0; l_回 < C_浅い枝の回数; l_回++)
            {
                var l_始まり = TipClipper.Get_始まりの表(p_unitig群, l_k長);
                List<(string A_枝, string A_道)> l_候補 = [];
                foreach (var l_unitig in p_unitig群)
                {
                    foreach (var l_枝 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                    {
                        if (l_枝.Length > (2 * l_k長) - 1 || TipClipper.Get_続き(l_始まり, l_枝, l_k長).Count != 0)
                        {
                            continue;
                        }

                        var l_前 = TipClipper.Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長);
                        if (l_前.Count != 1)
                        {
                            continue;
                        }

                        // 分岐点から出る、枝より先まで続く道のうち最も長いもの
                        var l_道 = TipClipper.Get_続き(l_始まり, Util.V_逆相補(l_前[0]), l_k長)
                            .Where(x => !string.Equals(x, l_枝, StringComparison.Ordinal) && TipClipper.Is先まで続く(l_始まり, x, l_枝.Length + l_k長, l_k長))
                            .OrderByDescending(static x => x.Length).ThenBy(static x => x, StringComparer.Ordinal).FirstOrDefault();
                        if (l_道 is not null)
                        {
                            l_候補.Add((l_枝, l_道[..Math.Min(l_道.Length, l_枝.Length)]));
                        }
                    }
                }

                // 本物の違いとみなかった泡 (読み誤りとしても潰さなかった、短いホモポリマーの長さ違いなど) の浅い側も、同じ比で刈る
                foreach (var (l_道1, l_道2, _) in BubblePopper.Get_泡の候補(p_unitig群, p_索引))
                {
                    if (!l_変異の枝.Contains(UnitigBuilder.Get_正規向き(l_道1)) && !l_変異の枝.Contains(UnitigBuilder.Get_正規向き(l_道2)))
                    {
                        l_候補.Add((l_道1, l_道2));
                        l_候補.Add((l_道2, l_道1));
                    }
                }

                if (l_候補.Count == 0)
                {
                    break;
                }

                var l_深さ群 = p_深さ計.Get_深さ群([.. l_候補.SelectMany(static x => new[] { x.A_枝, x.A_道 })]);
                HashSet<string> l_刈る = new(StringComparer.Ordinal);
                for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
                {
                    var (l_枝の深さ, l_道の深さ) = (l_深さ群[2 * l_番], l_深さ群[(2 * l_番) + 1]);
                    if (l_道の深さ.A_合計 >= C_泡の最小断片数 && l_枝の深さ.A_合計 <= C_浅い枝の比 * l_道の深さ.A_合計 && l_刈る.Add(UnitigBuilder.Get_正規向き(l_候補[l_番].A_枝)))
                    {
                        Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 浅い枝を刈った (長さ {l_候補[l_番].A_枝.Length}, 深さ {l_枝の深さ.A_合計:F0}, 隣の道 {l_道の深さ.A_合計:F0})"));
                    }
                }

                if (l_刈る.Count == 0)
                {
                    break;
                }

                foreach (var l_枝 in l_刈る)
                {
                    TipClipper.V_除去_枝(p_索引, l_枝);
                }

                l_刈った数 += l_刈る.Count;
                p_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            if (l_刈った数 > 0)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 浅い行き止まりの枝とバブルの浅い側を {l_刈った数} 本刈った (隣の道の {C_浅い枝の比:P0} 以下の深さ)"));
            }
        }

        /// <summary>
        /// 本物の違いとしてまだ記録していないバブルを集める (本物の違いとみるだけの深さと割合がなければ、根拠が薄い印を付ける)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_変異群">本物の違いとみた泡 (これは除く)</param>
        /// <param name="p_枝の長さの倍率">枝の長さの上限 (k の倍数)</param>
        /// <returns>記録のないバブル</returns>
        private static List<変異の泡> Get_記録のない泡(List<string> p_unitig群, int p_k長, OriginalDepthMeter p_深さ計, List<変異の泡> p_変異群, int p_枝の長さの倍率)
        {
            HashSet<string> l_変異の枝 = new(p_変異群.SelectMany(static x => new[] { UnitigBuilder.Get_正規向き(x.A_多数側の道), UnitigBuilder.Get_正規向き(x.A_少数側の道), }), StringComparer.Ordinal);
            var l_候補 = BubblePopper.Get_泡の候補(p_unitig群, p_k長, p_枝の長さの倍率)
                .Where(x => !l_変異の枝.Contains(UnitigBuilder.Get_正規向き(x.A_道1)) && !l_変異の枝.Contains(UnitigBuilder.Get_正規向き(x.A_道2)))
                .ToList();
            if (l_候補.Count == 0)
            {
                return [];
            }

            var l_深さ群 = p_深さ計.Get_深さ群([.. l_候補.SelectMany(static x => new[] { x.A_道1, x.A_道2, })]);
            List<変異の泡> l_結果 = [];
            for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
            {
                var (l_道1, l_道2, l_種類) = l_候補[l_番];
                var (l_深さ1, l_深さ2) = (l_深さ群[2 * l_番], l_深さ群[(2 * l_番) + 1]);
                var (l_深い道, l_浅い道, l_深い, l_浅い) = l_深さ1.A_合計 >= l_深さ2.A_合計 ? (l_道1, l_道2, l_深さ1, l_深さ2) : (l_道2, l_道1, l_深さ2, l_深さ1);
                l_結果.Add(new 変異の泡(l_深い道, l_浅い道, l_種類, l_深い.A_合計, l_浅い.A_合計, A_Is通した: false) { A_Is根拠が薄い = BubblePopper.Get_判定(l_道1, l_道2, l_種類, l_深さ1, l_深さ2) != 泡の判定.変異 });
            }

            return l_結果;
        }

        /// <summary>
        /// 切ったまま残した泡のうち、枝の長さが同じで、前後に 1 本ずつ配列の続くものを集める
        /// </summary>
        /// <param name="p_変異群">本物の違いとみた泡</param>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>扱う泡</returns>
        private static List<扱う泡> Get_泡群(List<変異の泡> p_変異群, Dictionary<string, List<string>> p_始まり, int p_k長)
        {
            List<扱う泡> l_泡群 = [];
            for (var l_番 = 0; l_番 < p_変異群.Count; l_番++)
            {
                var l_泡 = p_変異群[l_番];
                var l_短い方の長さ = Math.Min(l_泡.A_多数側の道.Length, l_泡.A_少数側の道.Length);
                if (l_泡.A_Is通した || l_短い方の長さ < C_窓の長さ)
                {
                    continue;
                }

                var l_前 = TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_泡.A_多数側の道), p_k長);
                var l_後 = TipClipper.Get_続き(p_始まり, l_泡.A_多数側の道, p_k長);
                if (l_前.Count != 1 || l_後.Count != 1)
                {
                    continue;
                }

                var l_入口 = Util.V_逆相補(l_前[0]);
                var l_出口 = l_後[0];
                // 前後の配列が泡の枝そのものなら (泡が続けて並ぶ、枝が輪になる)、単純な泡ではないので扱わない
                if (Is枝(l_入口, l_泡) || Is枝(l_出口, l_泡))
                {
                    continue;
                }

                var l_違い = 0;
                while (l_違い < l_短い方の長さ && l_泡.A_多数側の道[l_違い] == l_泡.A_少数側の道[l_違い])
                {
                    l_違い++;
                }

                var l_窓の始まり = Math.Clamp(l_違い - (C_窓の長さ / 2), 0, l_短い方の長さ - C_窓の長さ);
                l_泡群.Add(new 扱う泡(l_番, l_泡, l_入口, l_出口, l_窓の始まり) { A_泡番号 = l_泡群.Count });
            }

            return l_泡群;
        }

        /// <summary>
        /// 配列が泡のどちらかの枝か (向きを問わない)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_泡">泡</param>
        /// <returns>枝なら真</returns>
        private static bool Is枝(string p_配列, 変異の泡 p_泡)
        {
            var l_正規 = UnitigBuilder.Get_正規向き(p_配列);
            return string.Equals(l_正規, UnitigBuilder.Get_正規向き(p_泡.A_多数側の道), StringComparison.Ordinal) || string.Equals(l_正規, UnitigBuilder.Get_正規向き(p_泡.A_少数側の道), StringComparison.Ordinal);
        }

        /// <summary>
        /// 泡の出口の配列が次の泡の入口の配列になる並びをたどり、泡の鎖に並べる
        /// </summary>
        /// <param name="p_泡群">扱う泡</param>
        /// <returns>鎖 (鎖ごとに、泡と向き (真なら逆向き) の並び)</returns>
        private static List<List<(int A_泡, bool A_Is逆)>> Get_泡の鎖(List<扱う泡> p_泡群)
        {
            // 向きのついた入口の配列 → 泡と向き
            Dictionary<string, List<(int A_泡, bool A_Is逆)>> l_入口の表 = new(StringComparer.Ordinal);
            for (var l_番 = 0; l_番 < p_泡群.Count; l_番++)
            {
                foreach (var l_Is逆 in new[] { false, true, })
                {
                    var (l_入口, _) = p_泡群[l_番].Get_前後(l_Is逆);
                    if (!l_入口の表.TryGetValue(l_入口, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_入口の表[l_入口] = l_一覧;
                    }

                    l_一覧.Add((l_番, l_Is逆));
                }
            }

            (int A_泡, bool A_Is逆)? Get_次((int A_泡, bool A_Is逆) p_今)
            {
                var (_, l_出口) = p_泡群[p_今.A_泡].Get_前後(p_今.A_Is逆);
                return l_入口の表.TryGetValue(l_出口, out var l_一覧) && l_一覧.Count == 1 && l_一覧[0].A_泡 != p_今.A_泡 ? l_一覧[0] : null;
            }

            bool Has前((int A_泡, bool A_Is逆) p_今)
            {
                return Get_次((p_今.A_泡, !p_今.A_Is逆)) is { } l_前 && l_前.A_泡 != p_今.A_泡;
            }

            var l_済み = new bool[p_泡群.Count];
            List<List<(int A_泡, bool A_Is逆)>> l_鎖群 = [];
            // 前に泡のない所から始め、残った輪は番号の小さい泡から始める
            foreach (var l_Is輪も in new[] { false, true, })
            {
                for (var l_番 = 0; l_番 < p_泡群.Count; l_番++)
                {
                    if (l_済み[l_番])
                    {
                        continue;
                    }

                    (int A_泡, bool A_Is逆)? l_始め = !Has前((l_番, false)) ? (l_番, false) : !Has前((l_番, true)) ? (l_番, true) : l_Is輪も ? (l_番, false) : null;
                    if (l_始め is not { } l_今)
                    {
                        continue;
                    }

                    List<(int A_泡, bool A_Is逆)> l_鎖 = [];
                    while (!l_済み[l_今.A_泡])
                    {
                        l_済み[l_今.A_泡] = true;
                        l_鎖.Add(l_今);
                        if (Get_次(l_今) is not { } l_次)
                        {
                            break;
                        }

                        l_今 = l_次;
                    }

                    l_鎖群.Add(l_鎖);
                }
            }

            return l_鎖群;
        }

        /// <summary>
        /// 枝の窓と、前後の配列の深さを測る窓の表を作る (unitig 群の中で 2 回以上出る窓は使わない)
        /// </summary>
        /// <param name="p_泡群">扱う泡</param>
        /// <param name="p_鎖群">泡の鎖</param>
        /// <param name="p_unitig群">unitig 群</param>
        /// <returns>窓の表</returns>
        private static 窓の表 Get_窓の表(List<扱う泡> p_泡群, List<List<(int A_泡, bool A_Is逆)>> p_鎖群, List<string> p_unitig群)
        {
            var l_表 = new 窓の表();
            for (var l_番 = 0; l_番 < p_泡群.Count; l_番++)
            {
                for (var l_枝 = 0; l_枝 < 2; l_枝++)
                {
                    if (Get_正規の値(p_泡群[l_番].Get_枝(l_枝).AsSpan(p_泡群[l_番].A_窓の始まり, C_窓の長さ)) is { } l_値)
                    {
                        l_表.V_足す(l_値, 窓の種類.枝, l_番, l_枝);
                    }
                }
            }

            // 前後の配列 (鎖の中で隣り合う泡の間の配列は 1 つにまとまる)
            Dictionary<string, int> l_配列の番号 = new(StringComparer.Ordinal);
            foreach (var l_泡 in p_泡群)
            {
                foreach (var l_配列 in new[] { l_泡.A_入口, l_泡.A_出口, })
                {
                    var l_正規 = UnitigBuilder.Get_正規向き(l_配列);
                    if (l_配列の番号.ContainsKey(l_正規))
                    {
                        continue;
                    }

                    var l_番号 = l_配列の番号.Count;
                    l_配列の番号[l_正規] = l_番号;
                    var l_位置の数 = l_正規.Length - C_窓の長さ + 1;
                    var l_間隔 = Math.Max(1, l_位置の数 / C_深さの窓の数);
                    for (var l_位置 = 0; l_位置 < l_位置の数; l_位置 += l_間隔)
                    {
                        if (Get_正規の値(l_正規.AsSpan(l_位置, C_窓の長さ)) is { } l_値)
                        {
                            l_表.V_足す(l_値, 窓の種類.深さ, l_番号, 0);
                        }
                    }
                }
            }

            l_表.A_配列の番号 = l_配列の番号;
            l_表.V_除く_重なり(p_unitig群);
            return l_表;
        }

        /// <summary>
        /// 元のリードを 1 回読み、断片ごとに泡の枝の窓と深さの窓を数える
        /// </summary>
        /// <param name="p_表">窓の表</param>
        /// <param name="p_泡の数">泡の数</param>
        /// <param name="p_鎖群">泡の鎖</param>
        /// <param name="p_もつれ群">もつれ</param>
        /// <param name="p_ライブラリ群">ライブラリ</param>
        /// <returns>数えた結果</returns>
        private static 数え Get_数え(窓の表 p_表, int p_泡の数, List<List<(int A_泡, bool A_Is逆)>> p_鎖群, List<もつれ> p_もつれ群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            var l_数え = new 数え(p_泡の数) { A_深さの窓 = new int[p_表.A_深さの窓の数], A_表 = p_表, A_もつれの道の数 = [.. p_もつれ群.Select(static x => new int[x.A_道群.Count])] };
            // もつれの道の芯 (道どうしの違う所を含む配列) は、頭の窓で引いてから芯全体を比べる
            Dictionary<ulong, List<(int A_もつれ, int A_道, string A_芯)>> l_芯の頭 = new(KmerComparer.S_共通);
            for (var l_番 = 0; l_番 < p_もつれ群.Count; l_番++)
            {
                for (var l_道 = 0; l_道 < p_もつれ群[l_番].A_道群.Count; l_道++)
                {
                    var l_芯 = p_もつれ群[l_番].Get_芯(l_道);
                    foreach (var l_向き in new[] { l_芯, Util.V_逆相補(l_芯), })
                    {
                        if (ReadStartCounter.Get_詰めた値(l_向き, 0, C_窓の長さ) is not { } l_値)
                        {
                            continue;
                        }

                        if (!l_芯の頭.TryGetValue(l_値, out var l_一覧))
                        {
                            l_一覧 = [];
                            l_芯の頭[l_値] = l_一覧;
                        }

                        l_一覧.Add((l_番, l_道, l_向き));
                    }
                }
            }

            // 鎖の中で隣り合う泡の組 (前の泡, 次の泡) → 組の番号
            Dictionary<(int, int), int> l_組の番号 = [];
            foreach (var l_鎖 in p_鎖群)
            {
                for (var l_番 = 0; l_番 + 1 < l_鎖.Count; l_番++)
                {
                    l_組の番号[(l_鎖[l_番].A_泡, l_鎖[l_番 + 1].A_泡)] = l_組の番号.Count;
                }
            }

            l_数え.V_用意_組(l_組の番号);
            var l_覆い = ulong.MaxValue >> ((sizeof(ulong) * 8) - (2 * C_窓の長さ));

            // 断片を束にして並列に照合し、当たった断片だけを元の順で数えに足す
            var (l_リード数, l_塩基数) = (0L, 0L);
            foreach (var l_束 in FastqReader.Get_全ペア塩基列(p_ライブラリ群).Chunk(C_まとめる数))
            {
                l_リード数 += l_束.Sum(static x => (x.A_順リード.Length > 0 ? 1L : 0L) + (x.A_逆リード.Length > 0 ? 1L : 0L));
                l_塩基数 += l_束.Sum(static x => (long)x.A_順リード.Length + x.A_逆リード.Length);
                var l_当たり群 = new 断片の当たり?[l_束.Length];
                _ = Parallel.For(0, l_束.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, x => l_当たり群[x] = Get_当たり(l_束[x].A_順リード, l_束[x].A_逆リード));
                foreach (var l_断片 in l_当たり群.OfType<断片の当たり>())
                {
                    foreach (var l_窓 in l_断片.A_深さ)
                    {
                        l_数え.A_深さの窓[l_窓]++;
                    }

                    if (l_断片.A_泡.Count > 0)
                    {
                        l_数え.V_足す_断片(l_断片.A_泡);
                    }

                    // 同じもつれの 2 本以上の道に当たった断片 (芯が重なる道どうし) は数えない
                    foreach (var l_組 in l_断片.A_もつれ.GroupBy(static x => x.A_もつれ).Where(static x => x.Count() == 1))
                    {
                        l_数え.A_もつれの道の数[l_組.Key][l_組.First().A_道]++;
                    }
                }
            }

            l_数え.A_平均リード長 = (double)l_塩基数 / Math.Max(1L, l_リード数);
            return l_数え;

            断片の当たり? Get_当たり(string p_順リード, string p_逆リード)
            {
                断片の当たり? l_結果 = null;
                for (var l_リード番 = 0; l_リード番 < 2; l_リード番++)
                {
                    var l_リード = l_リード番 == 0 ? p_順リード : p_逆リード;
                    var l_値 = 0UL;
                    var l_逆値 = 0UL;
                    var l_続いた数 = 0;
                    for (var l_位置 = 0; l_位置 < l_リード.Length; l_位置++)
                    {
                        var l_ID = Util.Get_塩基ID(l_リード[l_位置]);
                        if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                        {
                            l_続いた数 = 0;
                            continue;
                        }

                        var l_符号 = (ulong)(l_ID - 1);
                        l_値 = ((l_値 << 2) | l_符号) & l_覆い;
                        l_逆値 = (l_逆値 >> 2) | ((3UL - l_符号) << (2 * (C_窓の長さ - 1)));
                        l_続いた数++;
                        if (l_続いた数 < C_窓の長さ)
                        {
                            continue;
                        }

                        if (l_芯の頭.Count > 0 && l_芯の頭.TryGetValue(l_値, out var l_芯群))
                        {
                            var l_開始 = l_位置 - C_窓の長さ + 1;
                            foreach (var (l_もつれ, l_道, l_芯) in l_芯群)
                            {
                                if (l_開始 + l_芯.Length <= l_リード.Length && l_リード.AsSpan(l_開始, l_芯.Length).SequenceEqual(l_芯))
                                {
                                    _ = (l_結果 ??= new()).A_もつれ.Add((l_もつれ, l_道));
                                }
                            }
                        }

                        var l_Is順 = l_値 <= l_逆値;
                        if (!p_表.Try_引く(l_Is順 ? l_値 : l_逆値, out var l_項目))
                        {
                            continue;
                        }

                        if (l_項目.A_種類 == 窓の種類.深さ)
                        {
                            _ = (l_結果 ??= new()).A_深さ.Add(l_項目.A_窓の番号);
                        }
                        else
                        {
                            // 向きは、窓の正規向きとリード 1 の向きが合うか (リード 2 は相方なので反対向き)
                            (l_結果 ??= new()).A_泡.Add((l_項目.A_番号, l_項目.A_枝, (l_リード番 * 1000) + l_位置, l_Is順 == (l_リード番 == 0)));
                        }
                    }
                }

                return l_結果;
            }
        }

        /// <summary>
        /// 鎖を、深さの合う泡が連鎖で続く所ごとに相のブロックに分け、通す株を決める
        /// </summary>
        /// <param name="p_泡群">扱う泡</param>
        /// <param name="p_鎖群">泡の鎖</param>
        /// <param name="p_数え">数えた結果</param>
        /// <returns>ブロック</returns>
        private static List<相のブロック> Get_ブロック群(List<扱う泡> p_泡群, List<List<(int A_泡, bool A_Is逆)>> p_鎖群, 数え p_数え)
        {
            List<相のブロック> l_ブロック群 = [];
            foreach (var l_鎖 in p_鎖群)
            {
                List<ブロックの要素> l_今 = [];
                for (var l_番 = 0; l_番 < l_鎖.Count; l_番++)
                {
                    var (l_泡番, l_Is逆) = l_鎖[l_番];
                    var l_泡 = p_泡群[l_泡番];
                    var l_枝の和 = p_数え.A_枝の数[l_泡番, 0] + p_数え.A_枝の数[l_泡番, 1];
                    var (l_入口の深さ, l_出口の深さ) = (p_数え.Get_配列の深さ(l_泡.A_入口), p_数え.Get_配列の深さ(l_泡.A_出口));
                    var l_Is合う = p_数え.A_表!.Has両方の枝の窓(l_泡番) && Is深さが合う(l_枝の和, l_入口の深さ, l_出口の深さ);
                    var l_組の内訳 = l_番 > 0 && p_数え.Get_組(l_鎖[l_番 - 1].A_泡, l_泡番) is { } l_前の組 ? FormattableString.Invariant($"、前の泡との断片 {l_前の組.A_形ごとの数[0, 0]}/{l_前の組.A_形ごとの数[0, 1]}/{l_前の組.A_形ごとの数[1, 0]}/{l_前の組.A_形ごとの数[1, 1]} (位置 {l_前の組.A_位置の種類}, 向き {l_前の組.A_順の数}:{l_前の組.A_逆の数})") : string.Empty;
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] バブル (枝 {l_泡.A_記録.A_多数側の道.Length} bp) の断片 {p_数え.A_枝の数[l_泡番, 0]}:{p_数え.A_枝の数[l_泡番, 1]}、前後の深さ {l_入口の深さ?.ToString("F0") ?? "-"}/{l_出口の深さ?.ToString("F0") ?? "-"}{(l_Is合う ? string.Empty : " (深さが合わず切ったまま)")}{l_組の内訳}"));
                    if (!l_Is合う)
                    {
                        V_締める(l_ブロック群, l_今, p_数え);
                        l_今 = [];
                        continue;
                    }

                    // 前の泡と連鎖していれば同じブロックに足し、株ごとの枝の番号を前の泡から引き継ぐ
                    if (l_今.Count > 0 && l_番 > 0 && l_今[^1].A_泡.A_元の番号 == p_泡群[l_鎖[l_番 - 1].A_泡].A_元の番号
                        && p_数え.Get_組(l_鎖[l_番 - 1].A_泡, l_泡番) is { } l_組
                        && Get_連鎖(l_組.A_形ごとの数, l_組.A_位置の種類, l_組.A_順の数, l_組.A_逆の数) is { } l_Is入れ替わり)
                    {
                        var l_前 = l_今[^1];
                        var l_株0の枝 = l_Is入れ替わり ? 1 - l_前.A_株の枝[0] : l_前.A_株の枝[0];
                        l_今.Add(new ブロックの要素(l_泡, l_Is逆, [l_株0の枝, 1 - l_株0の枝]));
                        continue;
                    }

                    V_締める(l_ブロック群, l_今, p_数え);
                    l_今 = [new ブロックの要素(l_泡, l_Is逆, [0, 1])];
                }

                V_締める(l_ブロック群, l_今, p_数え);
            }

            return l_ブロック群;
        }

        /// <summary>
        /// 集めた要素を 1 つのブロックにし、断片の数の多い株を通す株にする
        /// </summary>
        /// <param name="p_ブロック群">ブロック (ここに足す)</param>
        /// <param name="p_要素群">ブロックの要素 (空なら何もしない)</param>
        /// <param name="p_数え">数えた結果</param>
        private static void V_締める(List<相のブロック> p_ブロック群, List<ブロックの要素> p_要素群, 数え p_数え)
        {
            if (p_要素群.Count == 0)
            {
                return;
            }

            var l_株の数 = new double[2];
            foreach (var l_要素 in p_要素群)
            {
                for (var l_株 = 0; l_株 < 2; l_株++)
                {
                    l_株の数[l_株] += p_数え.A_枝の数[l_要素.A_泡.A_泡番号, l_要素.A_株の枝[l_株]];
                }
            }

            // 数が同じなら、最初の泡の多数側 (深い側として記録した枝) を持つ株を通す
            var l_通す株 = l_株の数[1] > l_株の数[0] ? 1 : 0;
            var l_割合 = l_株の数[1 - l_通す株] / Math.Max(1D, l_株の数[0] + l_株の数[1]);
            p_ブロック群.Add(new 相のブロック([.. p_要素群], l_通す株, l_株の数[l_通す株], l_株の数[1 - l_通す株], l_割合 >= C_同点の割合));
        }

        /// <summary>
        /// ブロックの中を 1 つの株の枝でたどった道を綴る (最初の泡の枝の始まりから最後の泡の枝の終わりまで)
        /// </summary>
        /// <param name="p_ブロック">ブロック</param>
        /// <param name="p_株">株 (0 か 1)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>道</returns>
        private static string Get_ブロックの道(相のブロック p_ブロック, int p_株, int p_k長)
        {
            var l_道 = new System.Text.StringBuilder();
            for (var l_番 = 0; l_番 < p_ブロック.A_要素群.Count; l_番++)
            {
                var l_要素 = p_ブロック.A_要素群[l_番];
                var l_枝 = l_要素.Get_向きの枝(l_要素.A_株の枝[p_株]);
                if (l_番 == 0)
                {
                    _ = l_道.Append(l_枝);
                    continue;
                }

                var (l_入口, _) = l_要素.A_泡.Get_前後(l_要素.A_Is逆);
                _ = l_道.Append(l_入口.AsSpan(p_k長 - 1)).Append(l_枝.AsSpan(p_k長 - 1));
            }

            return l_道.ToString();
        }

        /// <summary>
        /// 入口と出口の配列が 1 つずつで、その間が 3 本か 4 本の道に分かれる閉じたもつれを集める
        /// </summary>
        /// <remarks>
        /// 近い所 (k 以内) に違いが 2 つあり、株が 3 つ以上あると、単純な泡にならず、入口から出口まで 3 本以上の道が絡む (PR8 の分節 3 で 3 本)。
        /// 中の配列はどれも、前後の繋がりがもつれの中か入口・出口だけにあるもの (外と繋がらない) に限る。
        /// </remarks>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_上限">扱うもつれの大きさの上限</param>
        /// <returns>もつれ</returns>
        private static List<もつれ> Get_もつれ群(List<string> p_unitig群, Dictionary<string, List<string>> p_始まり, int p_k長, もつれの上限 p_上限)
        {
            List<もつれ> l_結果 = [];
            HashSet<string> l_見た = new(StringComparer.Ordinal);
            foreach (var l_unitig in p_unitig群)
            {
                foreach (var l_入口 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (TipClipper.Get_続き(p_始まり, l_入口, p_k長).Count < 2 || Get_もつれ(l_入口, p_始まり, p_k長, p_上限) is not { } l_もつれ)
                    {
                        continue;
                    }

                    // 同じもつれは、反対の向きからも見つかる
                    var l_鍵 = string.Join('|', new[] { UnitigBuilder.Get_正規向き(l_もつれ.A_入口), UnitigBuilder.Get_正規向き(l_もつれ.A_出口), }.Order(StringComparer.Ordinal));
                    if (l_見た.Add(l_鍵))
                    {
                        l_結果.Add(l_もつれ);
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 入口から先の道をたどり、閉じたもつれになっていれば返す
        /// </summary>
        /// <param name="p_入口">入口の配列 (向きつき、末尾から先が分かれる)</param>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_上限">扱うもつれの大きさの上限</param>
        /// <returns>もつれ (閉じていなければ null)</returns>
        private static もつれ? Get_もつれ(string p_入口, Dictionary<string, List<string>> p_始まり, int p_k長, もつれの上限 p_上限)
        {
            // 入口から、足した塩基と配列の数が上限以下の道を全部たどる
            List<List<string>> l_道群 = [];
            var l_長さの上限 = p_上限.A_長さの倍率 * p_k長;
            var l_Is大きすぎ = false;
            void V_たどる(List<string> p_道, int p_長さ)
            {
                if (l_Is大きすぎ)
                {
                    return;
                }

                var l_続き = TipClipper.Get_続き(p_始まり, p_道.Count == 0 ? p_入口 : p_道[^1], p_k長);
                if (l_続き.Count == 0 || p_長さ > l_長さの上限 || p_道.Count >= p_上限.A_配列の数)
                {
                    l_道群.Add(p_道);
                    l_Is大きすぎ |= l_道群.Count > 4 * p_上限.A_道の数;
                    return;
                }

                foreach (var l_次 in l_続き)
                {
                    if (p_道.Contains(l_次, StringComparer.Ordinal) || string.Equals(l_次, p_入口, StringComparison.Ordinal))
                    {
                        l_道群.Add(p_道);
                        continue;
                    }

                    V_たどる([.. p_道, l_次], p_長さ + l_次.Length - (p_k長 - 1));
                }
            }

            V_たどる([], 0);
            // 中の配列から外へ出て行き止まる短い枝 (少数の株の道の、カットオフ未満で途切れた端など) は、道でなく枝として除く
            bool Is短い行き止まり(string p_配列, bool p_Is後ろ)
            {
                return p_配列.Length <= (p_上限.A_枝の長さの倍率 * p_k長) - 1 && TipClipper.Get_続き(p_始まり, p_Is後ろ ? p_配列 : Util.V_逆相補(p_配列), p_k長).Count == 0;
            }

            HashSet<string> l_枝 = new(StringComparer.Ordinal);
            foreach (var l_枝の道 in l_道群.Where(x => x.Count >= (p_上限.A_Is広い ? 1 : 2) && Is短い行き止まり(x[^1], p_Is後ろ: true)).ToList())
            {
                _ = l_枝.Add(l_枝の道[^1]);
                _ = l_道群.Remove(l_枝の道);
            }

            if (l_Is大きすぎ || l_道群.Count < 2)
            {
                return null;
            }

            // 出口は、すべての道が通る最初の配列 (最も短い道の順で探す)。
            // 広げて探すときは、入口のすぐ次は出口にしない (入口から行き止まりの枝だけが出て、共通の短い配列を挟んでから道が分かれるとき、手前の継ぎ目も一緒に通すため)
            var l_最短 = l_道群.MinBy(static x => x.Count)!;
            var l_出口 = l_最短.FirstOrDefault(x => l_道群.All(y => y.IndexOf(x) >= (p_上限.A_Is広い ? 1 : 0)));
            if (l_出口 is null)
            {
                return null;
            }

            List<List<string>> l_中の並び = [.. l_道群.Select(x => x.Take(x.IndexOf(l_出口)).ToList()).DistinctBy(static x => string.Join('|', x), StringComparer.Ordinal)];
            if (l_中の並び.Count > p_上限.A_道の数 || l_中の並び.Any(static x => x.Count == 0))
            {
                return null;
            }

            // 道が 2 本で、どちらも 1 つの配列だけの単純な泡は、泡として扱う (ここでは 3 本以上の道か、枝の付いた絡みだけ。広げて探すときは、呼び出し側が選ぶ)
            if (l_中の並び.Count < 2 || (!p_上限.A_Is広い && l_中の並び.Count == 2 && l_枝.Count == 0 && l_中の並び.All(static x => x.Count == 1)))
            {
                return null;
            }

            // 中の配列の前後の繋がりは、もつれの中か入口・出口だけ (外と繋がるものは閉じたもつれでない)
            HashSet<string> l_中 = new(l_中の並び.SelectMany(static x => x), StringComparer.Ordinal);
            HashSet<string> l_中の正規 = new(l_中.Select(UnitigBuilder.Get_正規向き), StringComparer.Ordinal);
            if (l_中の正規.Contains(UnitigBuilder.Get_正規向き(p_入口)) || l_中の正規.Contains(UnitigBuilder.Get_正規向き(l_出口)) || string.Equals(UnitigBuilder.Get_正規向き(p_入口), UnitigBuilder.Get_正規向き(l_出口), StringComparison.Ordinal))
            {
                return null;
            }

            foreach (var l_配列 in l_中)
            {
                var l_後 = TipClipper.Get_続き(p_始まり, l_配列, p_k長);
                var l_前 = TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_配列), p_k長).Select(Util.V_逆相補);
                foreach (var l_外 in l_前.Where(x => !l_中.Contains(x) && !string.Equals(x, p_入口, StringComparison.Ordinal)).ToList())
                {
                    // 中の配列へ外から入ってくる短い行き止まりの枝も、枝として除く
                    if (!Is短い行き止まり(l_外, p_Is後ろ: false))
                    {
                        return null;
                    }

                    _ = l_枝.Add(l_外);
                }

                if (l_後.Any(x => !l_中.Contains(x) && !string.Equals(x, l_出口, StringComparison.Ordinal) && !l_枝.Contains(x)))
                {
                    return null;
                }
            }

            if (l_枝.Select(UnitigBuilder.Get_正規向き).Any(l_中の正規.Contains))
            {
                return null;
            }

            l_中の正規.UnionWith(l_枝.Select(UnitigBuilder.Get_正規向き));

            if (TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_出口), p_k長).Select(Util.V_逆相補).Any(x => !l_中.Contains(x)))
            {
                return null;
            }

            // 道を綴る (入口の末尾 k-1 塩基から、出口の先頭 k-1 塩基まで)。芯が別の道の芯に含まれると、リードがどちらの道か分からないのでほどかない (広げて探すときは、含まれなくなるまで前後を延ばす。短い繰り返しの中で長さが違う道は、10 塩基では見分けられない)
            List<もつれの道> l_道 = [.. l_中の並び.Select(x => new もつれの道(p_入口[^(p_k長 - 1)..] + string.Concat(x.Select(y => y[(p_k長 - 1)..])), [.. x.Select(UnitigBuilder.Get_正規向き)]))];
            var l_もつれ = new もつれ(p_入口, l_出口, [.. l_道.OrderBy(static x => x.A_配列, StringComparer.Ordinal)], [.. l_中の正規]);
            for (var l_余白 = C_芯の余白; l_余白 <= (p_上限.A_Is広い ? C_芯の余白の上限 : C_芯の余白); l_余白 += C_芯の余白)
            {
                l_もつれ = l_もつれ with { A_余白 = l_余白 };
                var l_芯群 = Enumerable.Range(0, l_道.Count).Select(l_もつれ.Get_芯).ToList();
                if (!l_芯群.Where((x, i) => l_芯群.Where((_, j) => j != i).Any(y => y.Contains(x, StringComparison.Ordinal))).Any())
                {
                    return l_もつれ;
                }
            }

            return null;
        }

        /// <summary>
        /// 道ごとの断片の数から、通す道を決める (多い道の断片が少なすぎるもつれはほどかない)
        /// </summary>
        /// <param name="p_もつれ群">もつれ</param>
        /// <param name="p_数え">数えた結果</param>
        /// <returns>ほどくもつれと通す道の番号、道ごとの断片の数</returns>
        private static List<(もつれ A_もつれ, int A_通す道, int[] A_道ごとの数)> Get_ほどいたもつれ(List<もつれ> p_もつれ群, 数え p_数え)
        {
            List<(もつれ A_もつれ, int A_通す道, int[] A_道ごとの数)> l_結果 = [];
            for (var l_番 = 0; l_番 < p_もつれ群.Count; l_番++)
            {
                var l_数 = Get_長さで補正した数(p_数え.A_もつれの道の数[l_番], [.. Enumerable.Range(0, p_もつれ群[l_番].A_道群.Count).Select(x => p_もつれ群[l_番].Get_芯(x).Length)], p_数え.A_平均リード長);
                // 数が同じなら、配列の辞書順で先の道 (並びの先) を通す
                var l_通す = Array.IndexOf(l_数, l_数.Max());
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] もつれ (道 {l_数.Length} 本、長さ {p_もつれ群[l_番].A_道群[0].A_配列.Length}) の道ごとの断片 {string.Join('/', l_数)}"));
                if (l_数[l_通す] >= C_泡の最小断片数)
                {
                    l_結果.Add((p_もつれ群[l_番], l_通す, l_数));
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 芯の長さの違う道の断片の数を、いちばん短い芯の道と比べられる数にそろえる
        /// </summary>
        /// <remarks>リードの中で芯が丸ごと収まる位置の数は、平均リード長 - 芯の長さ + 1 なので、長い芯ほど断片が少なく数えられる</remarks>
        /// <param name="p_数">道ごとの、芯を含む断片の数</param>
        /// <param name="p_芯の長さ">道ごとの芯の長さ</param>
        /// <param name="p_平均リード長">平均リード長</param>
        /// <returns>そろえた数 (長さが同じなら元の数のまま)</returns>
        public static int[] Get_長さで補正した数(int[] p_数, int[] p_芯の長さ, double p_平均リード長)
        {
            var l_最短 = p_芯の長さ.Min();
            double Get_位置の数(int p_長さ)
            {
                return Math.Max(1D, p_平均リード長 - p_長さ + 1D);
            }

            return [.. p_数.Select((x, i) => p_芯の長さ[i] == l_最短 ? x : (int)Math.Round(x * Get_位置の数(l_最短) / Get_位置の数(p_芯の長さ[i])))];
        }

        /// <summary>
        /// 31 塩基を 2 ビットずつ詰め、逆相補と小さいほうを返す (A/C/G/T 以外を含めば null)
        /// </summary>
        /// <param name="p_配列">窓の長さの塩基列</param>
        /// <returns>正規向きの値</returns>
        internal static ulong? Get_正規の値(ReadOnlySpan<char> p_配列)
        {
            var l_値 = 0UL;
            var l_逆値 = 0UL;
            foreach (var l_文字 in p_配列)
            {
                var l_ID = Util.Get_塩基ID(l_文字);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    return null;
                }

                var l_符号 = (ulong)(l_ID - 1);
                l_値 = (l_値 << 2) | l_符号;
                l_逆値 = (l_逆値 >> 2) | ((3UL - l_符号) << (2 * (p_配列.Length - 1)));
            }

            return Math.Min(l_値, l_逆値);
        }

        #endregion

        #region 内部の型

        /// <summary>
        /// 窓の種類
        /// </summary>
        private enum 窓の種類
        {
            /// <summary>
            /// 泡の枝を見分ける窓
            /// </summary>
            枝,

            /// <summary>
            /// 前後の配列の深さを測る窓
            /// </summary>
            深さ,
        }

        /// <summary>
        /// 扱う泡 (切ったまま残した、前後に 1 本ずつ配列の続く等長の泡)
        /// </summary>
        /// <param name="A_元の番号">泡の記録の並びの中の番号</param>
        /// <param name="A_記録">泡の記録 (枝 0 が多数側、枝 1 が少数側)</param>
        /// <param name="A_入口">泡の前の配列 (多数側の道の向き、末尾の k-1 塩基が枝の始まり)</param>
        /// <param name="A_出口">泡の後の配列 (多数側の道の向き、先頭の k-1 塩基が枝の終わり)</param>
        /// <param name="A_窓の始まり">枝の中で、枝を見分ける窓の始まり (最初に違う塩基のまわり)</param>
        private sealed record 扱う泡(int A_元の番号, 変異の泡 A_記録, string A_入口, string A_出口, int A_窓の始まり)
        {
            /// <summary>
            /// 扱う泡の並びの中の番号 (数えの添え字)
            /// </summary>
            public int A_泡番号 { get; init; } = -1;

            /// <summary>
            /// 枝 (多数側の道の向き)
            /// </summary>
            /// <param name="p_枝">枝の番号 (0 が多数側)</param>
            /// <returns>枝の道</returns>
            public string Get_枝(int p_枝)
            {
                return p_枝 == 0 ? this.A_記録.A_多数側の道 : this.A_記録.A_少数側の道;
            }

            /// <summary>
            /// 向きのついた前後の配列
            /// </summary>
            /// <param name="p_Is逆">逆向きにたどるか</param>
            /// <returns>入口と出口 (たどる向き)</returns>
            public (string A_入口, string A_出口) Get_前後(bool p_Is逆)
            {
                return p_Is逆 ? (Util.V_逆相補(this.A_出口), Util.V_逆相補(this.A_入口)) : (this.A_入口, this.A_出口);
            }
        }

        /// <summary>
        /// 扱うもつれの大きさの上限
        /// </summary>
        /// <param name="A_道の数">道の数</param>
        /// <param name="A_配列の数">1 本の道が通る配列の数</param>
        /// <param name="A_長さの倍率">入口から先に足す塩基の長さ (k の倍数)</param>
        /// <param name="A_枝の長さの倍率">行き止まりの枝とみる長さ (k の倍数。これより短いもの)</param>
        /// <param name="A_Is広い">入口から直に出る行き止まりの枝も枝とみて、単純な泡も返すか</param>
        private sealed record もつれの上限(int A_道の数, int A_配列の数, int A_長さの倍率, int A_枝の長さの倍率, bool A_Is広い)
        {
            /// <summary>
            /// 泡と一緒に数える小さいもつれ
            /// </summary>
            public static readonly もつれの上限 C_今まで = new(C_もつれの道の上限, C_もつれの配列の上限, C_もつれの長さの倍率, 2, false);

            /// <summary>
            /// 泡を通した後に、広げて探すもつれ
            /// </summary>
            public static readonly もつれの上限 C_広い = new(C_広いもつれの道の上限, C_広いもつれの配列の上限, C_広いもつれの長さの倍率, 3, true);
        }

        /// <summary>
        /// もつれの 1 本の道
        /// </summary>
        /// <param name="A_配列">道 (入口の末尾 k-1 塩基から出口の先頭 k-1 塩基まで)</param>
        /// <param name="A_中の配列">道が通る中の配列 (正規向き)</param>
        private sealed record もつれの道(string A_配列, List<string> A_中の配列);

        /// <summary>
        /// 入口と出口の間が 3 本以上の道に分かれる閉じたもつれ
        /// </summary>
        /// <param name="A_入口">入口の配列 (向きつき)</param>
        /// <param name="A_出口">出口の配列 (向きつき)</param>
        /// <param name="A_道群">道 (配列の辞書順)</param>
        /// <param name="A_中の配列">中の配列 (正規向き)</param>
        private sealed record もつれ(string A_入口, string A_出口, List<もつれの道> A_道群, List<string> A_中の配列)
        {
            /// <summary>
            /// 道が 2 本で、中の配列がその 2 本だけの単純な泡か
            /// </summary>
            public bool Is単純な泡 => this.A_道群.Count == 2 && this.A_中の配列.Count == 2 && this.A_道群.All(static x => x.A_中の配列.Count == 1);

            /// <summary>
            /// 芯の前後に付ける塩基の数
            /// </summary>
            public int A_余白 { get; init; } = C_芯の余白;

            /// <summary>
            /// 道の芯 (道どうしの最初に違う塩基の A_余白 塩基前から、最後に違う塩基の A_余白 塩基後まで)
            /// </summary>
            /// <remarks>
            /// 長さの違う道では、頭から同じ長さと末尾から同じ長さで切る。繰り返しの回数の違いは、頭からも末尾からも同じに見える所が重なるので、
            /// 重なる所 (繰り返しの全体) を芯に含める。
            /// </remarks>
            /// <param name="p_道">道の番号</param>
            /// <returns>芯</returns>
            public string Get_芯(int p_道)
            {
                var (l_始まり, l_終わり) = this.Get_芯の範囲(p_道);
                return this.A_道群[p_道].A_配列[l_始まり..l_終わり];
            }

            /// <summary>
            /// 道の中の芯の範囲
            /// </summary>
            /// <param name="p_道">道の番号</param>
            /// <returns>始まりと終わり (終わりは含まない)</returns>
            public (int A_始まり, int A_終わり) Get_芯の範囲(int p_道)
            {
                var l_最短 = this.A_道群.Min(static x => x.A_配列.Length);
                var l_頭から = Enumerable.Range(0, l_最短).TakeWhile(i => this.A_道群.All(x => x.A_配列[i] == this.A_道群[0].A_配列[i])).Count();
                var l_末尾から = Enumerable.Range(1, l_最短).TakeWhile(i => this.A_道群.All(x => x.A_配列[^i] == this.A_道群[0].A_配列[^i])).Count();
                var l_配列 = this.A_道群[p_道].A_配列;
                var l_始まり = Math.Max(0, Math.Min(l_頭から, l_最短 - l_末尾から) - this.A_余白);
                var l_終わり = Math.Min(l_配列.Length, l_配列.Length - Math.Min(l_末尾から, l_最短 - l_頭から) + this.A_余白);
                return (l_始まり, Math.Max(l_終わり, l_始まり + C_窓の長さ));
            }
        }

        /// <summary>
        /// ブロックの中の 1 つの泡
        /// </summary>
        /// <param name="A_泡">泡</param>
        /// <param name="A_Is逆">鎖の向きが泡の多数側の道と逆か</param>
        /// <param name="A_株の枝">株 (0, 1) ごとの、その株が通る枝の番号</param>
        private sealed record ブロックの要素(扱う泡 A_泡, bool A_Is逆, int[] A_株の枝)
        {
            /// <summary>
            /// 枝 (多数側の道の向き)
            /// </summary>
            /// <param name="p_枝">枝の番号</param>
            /// <returns>枝の道</returns>
            public string Get_枝(int p_枝)
            {
                return this.A_泡.Get_枝(p_枝);
            }

            /// <summary>
            /// 鎖の向きの枝
            /// </summary>
            /// <param name="p_枝">枝の番号</param>
            /// <returns>枝の道 (鎖の向き)</returns>
            public string Get_向きの枝(int p_枝)
            {
                return this.A_Is逆 ? Util.V_逆相補(this.A_泡.Get_枝(p_枝)) : this.A_泡.Get_枝(p_枝);
            }
        }

        /// <summary>
        /// 相のブロック (連鎖で続く泡のまとまり)
        /// </summary>
        /// <param name="A_要素群">泡 (鎖の順)</param>
        /// <param name="A_通す株">通す株 (0 か 1)</param>
        /// <param name="A_通す数">通す株の枝の窓を含む断片の数 (泡の合計)</param>
        /// <param name="A_残す数">もう一方の株の枝の窓を含む断片の数 (泡の合計)</param>
        /// <param name="A_Is同点">どちらの株が多いか決まらないか</param>
        private sealed record 相のブロック(List<ブロックの要素> A_要素群, int A_通す株, double A_通す数, double A_残す数, bool A_Is同点);

        /// <summary>
        /// 窓の表の項目
        /// </summary>
        /// <param name="A_種類">窓の種類</param>
        /// <param name="A_番号">枝の窓なら泡の番号</param>
        /// <param name="A_枝">枝の窓なら枝の番号</param>
        /// <param name="A_窓の番号">深さの窓なら窓の通し番号</param>
        private readonly record struct 窓の項目(窓の種類 A_種類, int A_番号, int A_枝, int A_窓の番号);

        /// <summary>
        /// 窓 (31 塩基の正規向きの値) から、泡の枝か前後の配列の深さの窓かを引く表
        /// </summary>
        private sealed class 窓の表
        {
            /// <summary>
            /// 値 → 項目 (2 つ以上の窓に当たる値は除く)
            /// </summary>
            private readonly Dictionary<ulong, 窓の項目> _表 = new(KmerComparer.S_共通);

            /// <summary>
            /// 2 つ以上の窓に当たった値
            /// </summary>
            private readonly HashSet<ulong> _重なり = new(KmerComparer.S_共通);

            /// <summary>
            /// 使わない深さの窓の通し番号 (ほかの窓と値が重なったもの)
            /// </summary>
            private readonly HashSet<int> _使わない窓 = [];

            /// <summary>
            /// 深さの窓の、前後の配列ごとの通し番号の一覧
            /// </summary>
            public List<List<int>> A_配列ごとの窓 { get; } = [];

            /// <summary>
            /// 正規向きの前後の配列 → 番号
            /// </summary>
            public Dictionary<string, int> A_配列の番号 { get; set; } = new(StringComparer.Ordinal);

            /// <summary>
            /// 深さの窓の数
            /// </summary>
            public int A_深さの窓の数 { get; private set; }

            /// <summary>
            /// 窓を足す
            /// </summary>
            /// <param name="p_値">正規向きの値</param>
            /// <param name="p_種類">窓の種類</param>
            /// <param name="p_番号">枝なら泡の番号、深さなら前後の配列の番号</param>
            /// <param name="p_枝">枝の番号</param>
            public void V_足す(ulong p_値, 窓の種類 p_種類, int p_番号, int p_枝)
            {
                var l_窓の番号 = -1;
                if (p_種類 == 窓の種類.深さ)
                {
                    while (this.A_配列ごとの窓.Count <= p_番号)
                    {
                        this.A_配列ごとの窓.Add([]);
                    }

                    l_窓の番号 = this.A_深さの窓の数++;
                    this.A_配列ごとの窓[p_番号].Add(l_窓の番号);
                }

                if (this._重なり.Contains(p_値) || this._表.ContainsKey(p_値))
                {
                    if (this._表.Remove(p_値, out var l_前) && l_前.A_種類 == 窓の種類.深さ)
                    {
                        _ = this._使わない窓.Add(l_前.A_窓の番号);
                    }

                    if (l_窓の番号 >= 0)
                    {
                        _ = this._使わない窓.Add(l_窓の番号);
                    }

                    _ = this._重なり.Add(p_値);
                    return;
                }

                this._表[p_値] = new 窓の項目(p_種類, p_番号, p_枝, l_窓の番号);
            }

            /// <summary>
            /// unitig 群の中に 2 回以上出る枝の窓を除く (反復の中の窓は、どの泡の枝か決められない)
            /// </summary>
            /// <param name="p_unitig群">unitig 群</param>
            public void V_除く_重なり(List<string> p_unitig群)
            {
                Dictionary<ulong, int> l_回数 = new(KmerComparer.S_共通);
                foreach (var l_unitig in p_unitig群)
                {
                    for (var l_位置 = 0; l_位置 + C_窓の長さ <= l_unitig.Length; l_位置++)
                    {
                        if (Get_正規の値(l_unitig.AsSpan(l_位置, C_窓の長さ)) is { } l_値 && this._表.TryGetValue(l_値, out var l_項目) && l_項目.A_種類 == 窓の種類.枝)
                        {
                            l_回数[l_値] = l_回数.GetValueOrDefault(l_値) + 1;
                        }
                    }
                }

                foreach (var l_値 in l_回数.Where(static x => x.Value > 1).Select(static x => x.Key).ToList())
                {
                    _ = this._表.Remove(l_値);
                }
            }

            /// <summary>
            /// 泡の 2 本の枝の窓がどちらも表に残っているか (片方の窓が反復で除かれた泡は、枝ごとに数えられない)
            /// </summary>
            /// <param name="p_泡">泡の番号</param>
            /// <returns>どちらも残っていれば真</returns>
            public bool Has両方の枝の窓(int p_泡)
            {
                return this._表.Values.Count(x => x.A_種類 == 窓の種類.枝 && x.A_番号 == p_泡) == 2;
            }

            /// <summary>
            /// 深さの窓を使うか
            /// </summary>
            /// <param name="p_窓の番号">深さの窓の通し番号</param>
            /// <returns>使うなら真</returns>
            public bool Is使う窓(int p_窓の番号)
            {
                return !this._使わない窓.Contains(p_窓の番号);
            }

            /// <summary>
            /// 値の項目を引く
            /// </summary>
            /// <param name="p_値">正規向きの値</param>
            /// <param name="p_項目">項目</param>
            /// <returns>あれば真</returns>
            public bool Try_引く(ulong p_値, out 窓の項目 p_項目)
            {
                return this._表.TryGetValue(p_値, out p_項目);
            }
        }

        /// <summary>
        /// 1 つの断片が当たった窓と芯
        /// </summary>
        private sealed class 断片の当たり
        {
            /// <summary>
            /// 泡の枝の窓 (泡・枝・位置・向き)
            /// </summary>
            public List<(int A_泡, int A_枝, int A_位置, bool A_Is順)> A_泡 { get; } = [];

            /// <summary>
            /// 深さの窓の番号
            /// </summary>
            public HashSet<int> A_深さ { get; } = [];

            /// <summary>
            /// もつれの道の芯
            /// </summary>
            public HashSet<(int A_もつれ, int A_道)> A_もつれ { get; } = [];
        }

        /// <summary>
        /// 隣り合う 2 つの泡の組の数え
        /// </summary>
        private sealed class 組の数え
        {
            /// <summary>
            /// [前の泡の枝, 次の泡の枝] ごとの断片の数
            /// </summary>
            public int[,] A_形ごとの数 { get; } = new int[2, 2];

            /// <summary>
            /// 断片の位置 (前の泡の窓がどちらのリードのどこに出たか) の集まり
            /// </summary>
            public HashSet<int> A_位置 { get; } = [];

            /// <summary>
            /// 位置の種類の数
            /// </summary>
            public int A_位置の種類 => this.A_位置.Count;

            /// <summary>
            /// 順向きの断片の数
            /// </summary>
            public int A_順の数 { get; set; }

            /// <summary>
            /// 逆向きの断片の数
            /// </summary>
            public int A_逆の数 { get; set; }
        }

        /// <summary>
        /// 元のリードで数えた結果
        /// </summary>
        /// <param name="p_泡の数">泡の数</param>
        private sealed class 数え(int p_泡の数)
        {
            /// <summary>
            /// 組の番号
            /// </summary>
            private Dictionary<(int, int), int> _組の番号 = [];

            /// <summary>
            /// 組ごとの数え
            /// </summary>
            private 組の数え[] _組 = [];

            /// <summary>
            /// [泡, 枝] ごとの、枝の窓を含む断片の数
            /// </summary>
            public int[,] A_枝の数 { get; } = new int[p_泡の数, 2];

            /// <summary>
            /// もつれごと、道ごとの、芯を含む断片の数
            /// </summary>
            public int[][] A_もつれの道の数 { get; set; } = [];

            /// <summary>
            /// 平均リード長
            /// </summary>
            public double A_平均リード長 { get; set; }

            /// <summary>
            /// 深さの窓ごとの、窓を含む断片の数
            /// </summary>
            public int[] A_深さの窓 { get; set; } = [];

            /// <summary>
            /// 前後の配列ごとの深さの窓 (深さを返すのに使う)
            /// </summary>
            public 窓の表? A_表 { get; set; }

            /// <summary>
            /// 組を用意する
            /// </summary>
            /// <param name="p_組の番号">隣り合う泡の組 → 番号</param>
            public void V_用意_組(Dictionary<(int, int), int> p_組の番号)
            {
                this._組の番号 = p_組の番号;
                this._組 = [.. Enumerable.Range(0, p_組の番号.Count).Select(static _ => new 組の数え())];
            }

            /// <summary>
            /// 隣り合う泡の組の数え
            /// </summary>
            /// <param name="p_前">前の泡</param>
            /// <param name="p_次">次の泡</param>
            /// <returns>数え (組でなければ null)</returns>
            public 組の数え? Get_組(int p_前, int p_次)
            {
                return this._組の番号.TryGetValue((p_前, p_次), out var l_番号) ? this._組[l_番号] : null;
            }

            /// <summary>
            /// 1 つの断片の当たりを数える (同じ泡の両方の枝に当たった断片は、その泡では数えない)
            /// </summary>
            /// <param name="p_当たり">泡・枝・位置・向き</param>
            public void V_足す_断片(List<(int A_泡, int A_枝, int A_位置, bool A_Is順)> p_当たり)
            {
                Dictionary<int, (int A_枝, int A_位置, bool A_Is順)> l_泡ごと = [];
                HashSet<int> l_両方 = [];
                foreach (var (l_泡, l_枝, l_位置, l_Is順) in p_当たり)
                {
                    if (l_泡ごと.TryGetValue(l_泡, out var l_前) && l_前.A_枝 != l_枝)
                    {
                        _ = l_両方.Add(l_泡);
                    }
                    else
                    {
                        _ = l_泡ごと.TryAdd(l_泡, (l_枝, l_位置, l_Is順));
                    }
                }

                foreach (var l_泡 in l_両方)
                {
                    _ = l_泡ごと.Remove(l_泡);
                }

                foreach (var (l_泡, (l_枝, _, _)) in l_泡ごと)
                {
                    this.A_枝の数[l_泡, l_枝]++;
                }

                if (l_泡ごと.Count < 2)
                {
                    return;
                }

                foreach (var (l_前, (l_前の枝, l_前の位置, l_Is順)) in l_泡ごと)
                {
                    foreach (var (l_次, (l_次の枝, _, _)) in l_泡ごと)
                    {
                        if (this.Get_組(l_前, l_次) is not { } l_組)
                        {
                            continue;
                        }

                        l_組.A_形ごとの数[l_前の枝, l_次の枝]++;
                        if (l_組.A_位置.Count < C_位置の数の打ち切り)
                        {
                            _ = l_組.A_位置.Add((l_前の位置 * 2) + (l_Is順 ? 1 : 0));
                        }

                        if (l_Is順)
                        {
                            l_組.A_順の数++;
                        }
                        else
                        {
                            l_組.A_逆の数++;
                        }
                    }
                }
            }

            /// <summary>
            /// 前後の配列の深さ (深さの窓を含む断片の数の中央値)
            /// </summary>
            /// <param name="p_配列">前後の配列 (向きは問わない)</param>
            /// <returns>深さ (窓がなければ null)</returns>
            public double? Get_配列の深さ(string p_配列)
            {
                if (this.A_表 is null || !this.A_表.A_配列の番号.TryGetValue(UnitigBuilder.Get_正規向き(p_配列), out var l_番号) || l_番号 >= this.A_表.A_配列ごとの窓.Count)
                {
                    return null;
                }

                var l_数 = this.A_表.A_配列ごとの窓[l_番号].Where(this.A_表.Is使う窓).Select(x => this.A_深さの窓[x]).Order().ToList();
                return l_数.Count == 0 ? null : l_数[l_数.Count / 2];
            }
        }

        #endregion
    }
}
