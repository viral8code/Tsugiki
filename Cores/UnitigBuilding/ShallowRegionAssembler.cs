using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// カットオフに届かない浅い所を、控えの k-mer だけで別に組んで本体へ足す
    /// </summary>
    /// <remarks>
    /// カットオフは試料全体で 1 つなので、深さが場所で大きく違うと、リードが足りている浅い所も落ちる (ASFV で参照の 2 割近く、H3N2 で深さ 7 の分節 1 本)。
    /// 全体で下げると、深い所の読み誤りと宿主の浅い配列まで入って本体が切れるので、組み終えた本体はそのままにし、控えの k-mer だけを別の索引で組んで、次のものだけを足す。
    /// - 延び: 本体の行き止まりの端から続く配列。深さが急に落ちる所 (直前の C_落ち方の窓 個の中央値の C_落ち方の下限 倍に届かない所) で止める。分子の本当の端の先に付く、PCR のキメラなどを足さないため
    /// - つなぎ: 別々の本体の行き止まりの端どうしを結ぶ配列。どちらの端から見ても深さが急に落ちないものだけ
    /// - 離れ島: 本体のどこにも触れない配列 (C_本体の最短 に届かない小片は、初めからあっても離れ島と同じに扱う。宿主の浅い小片を延ばさないため)。リード対で本体 (か、足すと決めた配列) と結ばれるものだけ。浅い所の途中にさらに浅い所があると、間の配列は本体に触れない。
    ///   長さでは選ばない (ファージの試料では、宿主の浅い配列が 1,000 塩基を超えて何本も組める)
    /// 本体の途中に触れる控えの配列は、読み誤りの枝か少数派の株なので先に外す。延びと離れ島が本体の写しなら、少数派の株とみて足さない。
    /// 宿主の配列も、ライブラリを作るときに別々の断片がくっついた対で本体と結ばれて見えるので、離れ島から外へ出る対の半分以上が本体に着くことも求める
    /// (T7・HAdV-4・ワクシニアの宿主の離れ島では 4 割に届かず、ASFV の本物は 9 割を超えた)。本体よりずっと浅い配列は宿主とみて、延ばす元にも結ぶ相手にもしない。
    /// タイル状のアンプリコンでは、アンプリコンの端で深さが急に変わり、PCR のキメラも多いので使わない。控えがあるとき (多数側を通す書き方) だけ働く。
    /// </remarks>
    internal static class ShallowRegionAssembler
    {
        #region 定数

        /// <summary>
        /// 使う控えの k-mer の出現回数の下限
        /// </summary>
        public const ulong C_深さの下限 = 3UL;

        /// <summary>
        /// 足す延びの長さと、離れ島で新しく足す k-mer の数の下限 (初めからある小片が少し延びるだけの離れ島は足さない)
        /// </summary>
        public const int C_延びの最短 = 100;

        /// <summary>
        /// 足す離れ島の長さの下限 (塩基)
        /// </summary>
        public const int C_離れ島の最短 = 200;

        /// <summary>
        /// 離れ島を足すのに要る、本体と結ぶリード対の数の下限 (浅い所では対も数組しかない。ASFV で宿主の離れ島と本体を結ぶ対は 0 組だった)
        /// </summary>
        public const int C_結ぶ対の下限 = 2;

        /// <summary>
        /// 離れ島から外へ出るリード対のうち、本体か足す離れ島に着くものの割合の下限
        /// </summary>
        public const double C_結ぶ対の割合 = 0.5D;

        /// <summary>
        /// 延ばす元と、離れ島をリード対で結ぶ相手とみる、本体の unitig の長さの下限 (塩基。2k にも届かなければ使わない)
        /// </summary>
        public const int C_本体の最短 = 500;

        /// <summary>
        /// 本体とみる unitig の、最も大きい (長さと深さの積の) unitig に対する深さの比の下限
        /// </summary>
        /// <remarks>ASFV の浅い所の unitig (1 kb あまり) は、63-mer の深さで 0.03 倍に届かなかった</remarks>
        public const double C_本体の深さの比 = 0.01D;

        /// <summary>
        /// 深さの落ち方を見る、直前の k-mer の数
        /// </summary>
        public const int C_落ち方の窓 = 50;

        /// <summary>
        /// 直前の深さの中央値に対する、延ばしてよい k-mer の深さの比の下限
        /// </summary>
        public const double C_落ち方の下限 = 0.1D;

        /// <summary>
        /// 同じ分岐から出るほかの道に対する、外す短い枝の深さの比の上限
        /// </summary>
        public const double C_枝の深さの比 = 0.5D;

        /// <summary>
        /// 本体の端の配列を、控えの索引に写す長さ (k 長の倍数)
        /// </summary>
        public const int C_端の長さの倍数 = 3;

        /// <summary>
        /// 本体の写しとみる、本体にも出る種の割合の下限
        /// </summary>
        public const double C_写しの種の割合 = 0.3D;

        /// <summary>
        /// 写しかを見る種の長さ (塩基)
        /// </summary>
        public const int C_種の長さ = 15;

        /// <summary>
        /// リードを離れ島と本体に置く錨の長さの上限 (塩基)
        /// </summary>
        public const int C_錨の長さの上限 = 31;

        /// <summary>
        /// 枝を外して組み直す回数の上限
        /// </summary>
        public const int C_最大の回数 = 10;

        /// <summary>
        /// 一度に 1 つのスレッドへ渡すリード対の数
        /// </summary>
        private const int C_まとめる数 = 4_096;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 浅い所を組んで本体へ足し、unitig を組み直す
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (足したら組み直したものに変わる)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (足した k-mer はここに入る)</param>
        /// <param name="p_深さ計">深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_ライブラリ群">リード対のファイル (なければ離れ島は足さない)</param>
        /// <returns>足した配列 (本体の端の k-mer を含まない)</returns>
        public static List<string> V_足す(ref List<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, IReadOnlyList<(string A_順リード, string A_逆リード)>? p_ライブラリ群)
        {
            if (p_索引.A_控えkmer数 == 0)
            {
                return [];
            }

            var l_長い群 = Get_本体の配列(p_unitig群, p_深さ計, p_索引.A_k長);
            if (l_長い群.Count == 0)
            {
                return [];
            }

            var l_端 = Get_端の表(p_unitig群, l_長い群, p_索引);
            using var l_浅い索引 = p_索引.Get_控えから作る索引(C_深さの下限);
            V_写す(l_浅い索引, p_索引, l_端.A_小片群);
            V_外す_本体の途中に触れる枝(l_浅い索引, p_索引, l_端);
            V_写す(l_浅い索引, p_索引, l_端.A_端の配列群);
            V_刈る_浅い枝(l_浅い索引, p_索引);
            var l_区間群 = Get_区間群(UnitigBuilder.Get_unitig群(l_浅い索引), p_索引, l_端);
            l_区間群 = Get_写しでない区間(l_区間群, p_unitig群.Except(l_端.A_小片群, StringComparer.Ordinal), p_索引.A_k長);
            var l_付く区間 = Get_深さが続く区間(l_区間群, p_深さ計, p_索引.A_k長);
            var l_離れ島 = l_区間群.Where(static x => x.A_左 is null && x.A_右 is null).Select(static x => x.A_配列).ToList();
            var l_本体 = l_長い群.Concat(l_付く区間.Select(static x => x.A_配列)).ToList();
            var l_足す島 = Get_足す離れ島(l_離れ島, l_本体, p_ライブラリ群, p_索引.A_k長);
            if (l_付く区間.Count + l_足す島.Count == 0)
            {
                return [];
            }

            List<string> l_足した配列 = [.. l_付く区間.Select(static x => x.A_配列), .. l_足す島,];
            foreach (var l_配列 in l_足した配列)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_位置 = 0; l_位置 + p_索引.A_k長 <= l_塩基列.Length; l_位置++)
                {
                    var l_kmer = l_塩基列.AsSpan(l_位置, p_索引.A_k長);
                    if (!p_索引.Haskmer(l_kmer))
                    {
                        _ = p_索引.Is成功_追加_信頼kmer(l_kmer, p_索引.Get_控えカバレッジ(l_kmer));
                    }
                }
            }

            p_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            var l_つなぎの数 = l_付く区間.Count(static x => x.A_左 is not null && x.A_右 is not null);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] カットオフに届かない浅い所を別に組んで足した: 本体の端の延び {l_付く区間.Count - l_つなぎの数} 本、本体どうしのつなぎ {l_つなぎの数} 本、本体に触れない配列 {l_足す島.Count} 本 (合わせて {l_足した配列.Sum(x => x.Length - p_索引.A_k長 + 1):N0} bp。見出しの shallow に数を書く)"));
            return l_足した配列;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 長く、最も大きい unitig に比べて極端に浅くない unitig (延ばす元と、離れ島を結ぶ相手) を選ぶ
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>選んだ unitig</returns>
        private static HashSet<string> Get_本体の配列(List<string> p_unitig群, OriginalDepthMeter p_深さ計, int p_k長)
        {
            var l_長い群 = p_unitig群.Where(x => x.Length >= Math.Max(C_本体の最短, 2 * p_k長)).ToList();
            if (l_長い群.Count == 0)
            {
                return [];
            }

            // 深さは、4 等分した内側の 3 点の k-mer の中央値で見る (元のリードを 1 回なめるので、数える k-mer を少なくする)
            var l_深さ群 = p_深さ計.Get_深さ群([.. l_長い群.SelectMany(x => Enumerable.Range(1, 3).Select(y => x.Substring((x.Length - p_k長) * y / 4, p_k長))),])
                .Select(static x => x.A_合計)
                .Chunk(3)
                .Select(static x => x.Order().ElementAt(1))
                .ToList();
            var l_基準 = l_深さ群[Enumerable.Range(0, l_長い群.Count).MaxBy(x => l_長い群[x].Length * l_深さ群[x])];
            return l_長い群.Where((_, i) => l_深さ群[i] >= C_本体の深さの比 * l_基準).ToHashSet(StringComparer.Ordinal);
        }

        /// <summary>
        /// 本体の行き止まりの端と、両端とも行き止まりの短い小片を集める
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_長い群">本体とみる unitig (この端だけを延ばす)</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>端の表</returns>
        private static 端の表 Get_端の表(List<string> p_unitig群, HashSet<string> p_長い群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_表 = new 端の表(new(StringComparer.Ordinal), [], [], new(StringComparer.Ordinal));
            for (var l_番号 = 0; l_番号 < p_unitig群.Count; l_番号++)
            {
                var l_配列 = p_unitig群[l_番号];
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                var l_Is先頭が端 = p_索引.Get_入次数(l_塩基列.AsSpan(0, l_k長)) == 0;
                var l_Is末尾が端 = p_索引.Get_出次数(l_塩基列.AsSpan(l_塩基列.Length - l_k長)) == 0;
                if (l_配列.Length < Math.Max(C_本体の最短, 2 * l_k長))
                {
                    if (l_Is先頭が端 && l_Is末尾が端)
                    {
                        l_表.A_小片群.Add(l_配列);
                        l_表.A_小片のkmer.UnionWith(MinorPathRescuer.Get_kmer群(l_配列, l_k長).Select(UnitigBuilder.Get_正規向き));
                    }

                    continue;
                }

                if (!p_長い群.Contains(l_配列))
                {
                    continue;
                }

                foreach (var (l_向き, l_Is始まり) in new[] { (l_配列, l_Is先頭が端), (Util.V_逆相補(l_配列), l_Is末尾が端), })
                {
                    if (l_Is始まり)
                    {
                        l_表.A_始まり[l_向き[..l_k長]] = l_番号;
                        l_表.A_端の配列群.Add(l_向き[..Math.Min(l_向き.Length, C_端の長さの倍数 * l_k長)]);
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 本体の配列の k-mer を、控えの索引にも入れる
        /// </summary>
        /// <param name="p_浅い索引">控えの索引</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">入れる配列</param>
        private static void V_写す(TrustedKmerIndex p_浅い索引, TrustedKmerIndex p_索引, List<string> p_配列群)
        {
            foreach (var l_配列 in p_配列群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_位置 = 0; l_位置 + p_索引.A_k長 <= l_塩基列.Length; l_位置++)
                {
                    var l_kmer = l_塩基列.AsSpan(l_位置, p_索引.A_k長);
                    _ = p_浅い索引.Is成功_追加_信頼kmer(l_kmer, p_索引.Get_カバレッジ(l_kmer));
                }
            }
        }

        /// <summary>
        /// 控えの unitig のうち、端が本体の途中 (行き止まりの端と小片のほか) に隣り合うものを、控えの索引から外す
        /// </summary>
        /// <param name="p_浅い索引">控えの索引</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_端">端の表</param>
        private static void V_外す_本体の途中に触れる枝(TrustedKmerIndex p_浅い索引, TrustedKmerIndex p_索引, 端の表 p_端)
        {
            var l_k長 = p_索引.A_k長;
            var l_外す枝 = UnitigBuilder.Get_unitig群(p_浅い索引).Where(x => Get_本体の隣(x[^l_k長..], p_索引, p_端).Concat(Get_本体の隣(Util.V_逆相補(x[..l_k長]), p_索引, p_端)).Any(y => !p_端.A_始まり.ContainsKey(y))).ToList();
            foreach (var l_枝 in l_外す枝.Where(x => !p_端.A_小片のkmer.Contains(UnitigBuilder.Get_正規向き(x[..l_k長]))))
            {
                TipClipper.V_除去_枝(p_浅い索引, l_枝);
            }
        }

        /// <summary>
        /// k-mer の次に来る、本体の k-mer (小片は除く)
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_端">端の表</param>
        /// <returns>次の k-mer</returns>
        private static IEnumerable<string> Get_本体の隣(string p_kmer, TrustedKmerIndex p_索引, 端の表 p_端)
        {
            return Consts.塩基文字.Select(x => p_kmer[1..] + x).Where(x => Is本体のkmer(x, p_索引, p_端));
        }

        /// <summary>
        /// 本体の k-mer か (小片の k-mer は、浅い所の途中で所々だけカットオフを越えたものなので、本体とみない)
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_端">端の表</param>
        /// <returns>本体の k-mer なら真</returns>
        private static bool Is本体のkmer(string p_kmer, TrustedKmerIndex p_索引, 端の表 p_端)
        {
            return p_索引.Haskmer(Util.V_変換_塩基列(p_kmer)) && !p_端.A_小片のkmer.Contains(UnitigBuilder.Get_正規向き(p_kmer));
        }

        /// <summary>
        /// 控えの索引から、同じ分岐から出るほかの道より浅い短い枝を外す
        /// </summary>
        /// <param name="p_浅い索引">控えの索引 (本体の端の配列を写したもの)</param>
        /// <param name="p_索引">信頼できる k-mer 集合 (この k-mer だけでできた枝は外さない)</param>
        private static void V_刈る_浅い枝(TrustedKmerIndex p_浅い索引, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            for (var l_回 = 0; l_回 < C_最大の回数; l_回++)
            {
                var l_unitig群 = UnitigBuilder.Get_unitig群(p_浅い索引);
                var l_始まり = TipClipper.Get_始まりの表(l_unitig群, l_k長);
                List<string> l_外す枝 = [];
                foreach (var l_unitig in l_unitig群.Where(x => x.Length < 2 * l_k長 && !p_索引.Haskmer(Util.V_変換_塩基列(x[..l_k長])) && !p_索引.Haskmer(Util.V_変換_塩基列(x[^l_k長..]))))
                {
                    var l_深さ = TipClipper.Get_深さ(p_浅い索引, l_unitig, l_unitig.Length);
                    if (new[] { l_unitig, Util.V_逆相補(l_unitig), }.Any(x => TipClipper.Get_最も深い道(l_始まり, x, p_浅い索引) is { } l_道 && l_深さ <= C_枝の深さの比 * TipClipper.Get_深さ(p_浅い索引, l_道, (2 * l_k長) - 1)))
                    {
                        l_外す枝.Add(l_unitig);
                    }
                }

                if (l_外す枝.Count == 0)
                {
                    return;
                }

                foreach (var l_枝 in l_外す枝)
                {
                    TipClipper.V_除去_枝(p_浅い索引, l_枝);
                }
            }
        }

        /// <summary>
        /// 控えの unitig を本体の k-mer で区切り、足す候補の区間 (短すぎるものと、足すと本体に新しい分かれ道ができるものは除く) を集める
        /// </summary>
        /// <param name="p_浅いunitig群">控えの索引の unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_端">端の表</param>
        /// <returns>区間 (片側だけ本体に付くものは、付く側が左になる向き)</returns>
        private static List<区間> Get_区間群(List<string> p_浅いunitig群, TrustedKmerIndex p_索引, 端の表 p_端)
        {
            return [.. p_浅いunitig群
                .AsParallel()
                .AsOrdered()
                .WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数))
                .SelectMany(x => Get_unitigの区間群(x, p_索引, p_端)),];
        }

        /// <summary>
        /// 控えの unitig 1 本を本体の k-mer で区切り、足す候補の区間を集める
        /// </summary>
        /// <param name="p_unitig">控えの索引の unitig</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_端">端の表</param>
        /// <returns>区間</returns>
        private static List<区間> Get_unitigの区間群(string p_unitig, TrustedKmerIndex p_索引, 端の表 p_端)
        {
            var l_k長 = p_索引.A_k長;
            List<区間> l_結果 = [];
            var l_kmer群 = MinorPathRescuer.Get_kmer群(p_unitig, l_k長).ToList();
            var l_Is本体群 = l_kmer群.Select(x => Is本体のkmer(x, p_索引, p_端)).ToList();
            for (var l_始め = 0; l_始め < l_kmer群.Count; l_始め++)
            {
                if (l_Is本体群[l_始め])
                {
                    continue;
                }

                var l_終わり = l_始め;
                while (l_終わり + 1 < l_kmer群.Count && !l_Is本体群[l_終わり + 1])
                {
                    l_終わり++;
                }

                var l_配列 = p_unitig[l_始め..(l_終わり + l_k長)];
                var l_左 = l_始め > 0 ? p_unitig[Math.Max(0, l_始め - C_落ち方の窓)..(l_始め - 1 + l_k長)] : null;
                var l_右 = l_終わり + 1 < l_kmer群.Count ? p_unitig[(l_終わり + 1)..Math.Min(p_unitig.Length, l_終わり + C_落ち方の窓 + l_k長)] : null;
                var l_区間 = l_左 is null && l_右 is not null ? new 区間(Util.V_逆相補(l_配列), Util.V_逆相補(l_右), null) : new 区間(l_配列, l_左, l_右);
                var l_kmer数 = l_終わり - l_始め + 1;
                var l_新しいkmer数 = l_kmer群.Skip(l_始め).Take(l_kmer数).Count(x => !p_索引.Haskmer(Util.V_変換_塩基列(x)));
                var l_Is足りる = l_左 is null && l_右 is null ? l_配列.Length >= C_離れ島の最短 && l_新しいkmer数 >= C_延びの最短 : (l_左 is not null && l_右 is not null) || l_kmer数 >= C_延びの最短;
                if (l_Is足りる && l_新しいkmer数 > 0 && !Has余分な隣(l_区間, p_索引, p_端) && !Is同じ配列の両端(l_区間, p_端, l_k長))
                {
                    l_結果.Add(l_区間);
                }

                l_始め = l_終わり;
            }

            return l_結果;
        }

        /// <summary>
        /// 区間の k-mer が、付く端のほかの本体の k-mer と隣り合うか
        /// </summary>
        /// <param name="p_区間">区間</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_端">端の表</param>
        /// <returns>隣り合うなら真 (足すと本体に新しい分かれ道ができる)</returns>
        private static bool Has余分な隣(区間 p_区間, TrustedKmerIndex p_索引, 端の表 p_端)
        {
            var l_k長 = p_索引.A_k長;
            var l_後 = p_区間.A_右 is { } l_右 ? l_右[..l_k長] : null;
            var l_前 = p_区間.A_左 is { } l_左 ? Util.V_逆相補(l_左[^l_k長..]) : null;
            return Enumerable.Range(0, p_区間.A_配列.Length - l_k長 + 1).Select(x => p_区間.A_配列.Substring(x, l_k長)).Any(x => Get_本体の隣(x, p_索引, p_端).Any(y => y != l_後) || Get_本体の隣(Util.V_逆相補(x), p_索引, p_端).Any(y => y != l_前));
        }

        /// <summary>
        /// 区間の両側が、同じ unitig の両端に付くか (足すと環に閉じる)
        /// </summary>
        /// <param name="p_区間">区間</param>
        /// <param name="p_端">端の表</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>同じ unitig なら真</returns>
        private static bool Is同じ配列の両端(区間 p_区間, 端の表 p_端, int p_k長)
        {
            return p_区間.A_左 is { } l_左 && p_区間.A_右 is { } l_右
                && p_端.A_始まり.TryGetValue(Util.V_逆相補(l_左[^p_k長..]), out var l_左の番号)
                && p_端.A_始まり.TryGetValue(l_右[..p_k長], out var l_右の番号)
                && l_左の番号 == l_右の番号;
        }

        /// <summary>
        /// 延びと離れ島のうち、本体の写し (少数派の株など) でないものだけを残す
        /// </summary>
        /// <param name="p_区間群">区間</param>
        /// <param name="p_unitig群">本体の unitig 群 (小片は除く)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>残した区間 (つなぎはそのまま)</returns>
        private static List<区間> Get_写しでない区間(List<区間> p_区間群, IEnumerable<string> p_unitig群, int p_k長)
        {
            // 種は区間の側だけを覚え、本体を 1 回なめて見つかったものを印す (本体は宿主の配列で大きくなりうる)
            var l_種群 = p_区間群.Select(x => x.A_右 is not null ? [] : Get_種群(x.A_左 is null ? x.A_配列 : x.A_配列[(p_k長 - 1)..], C_種の長さ).Select(static y => y.A_種).ToList()).ToList();
            var l_探す種 = l_種群.SelectMany(static x => x).ToHashSet(KmerComparer.S_共通);
            HashSet<ulong> l_見つかった種 = new(KmerComparer.S_共通);
            foreach (var l_unitig in p_unitig群.Where(x => x.Length >= 2 * p_k長))
            {
                l_見つかった種.UnionWith(Get_種群(l_unitig, C_種の長さ).Concat(Get_種群(Util.V_逆相補(l_unitig), C_種の長さ)).Select(static x => x.A_種).Where(l_探す種.Contains));
            }

            return [.. p_区間群.Where((_, i) => l_種群[i].Count == 0 || l_種群[i].Count(l_見つかった種.Contains) < C_写しの種の割合 * l_種群[i].Count)];
        }

        /// <summary>
        /// 配列の決まった長さの塩基を詰めた値を、位置とともに順に返す (A/C/G/T 以外を含むものは飛ばす)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ">長さ (31 以下)</param>
        /// <returns>値と始まりの位置</returns>
        private static IEnumerable<(ulong A_種, int A_位置)> Get_種群(string p_配列, int p_長さ)
        {
            var l_覆い = (1UL << (2 * p_長さ)) - 1UL;
            var l_値 = 0UL;
            var l_続いた数 = 0;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_ID = Util.Get_塩基ID(p_配列[l_位置]);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_続いた数 = 0;
                    continue;
                }

                l_値 = ((l_値 << 2) | (uint)(l_ID - 1)) & l_覆い;
                if (++l_続いた数 >= p_長さ)
                {
                    yield return (l_値, l_位置 - p_長さ + 1);
                }
            }
        }

        /// <summary>
        /// 本体の端に付く区間のうち、元のリードでの深さが急に落ちないものを残す (延びは、急に落ちる所の手前で切る)
        /// </summary>
        /// <param name="p_区間群">区間</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>残した延びとつなぎ</returns>
        private static List<区間> Get_深さが続く区間(List<区間> p_区間群, OriginalDepthMeter p_深さ計, int p_k長)
        {
            var l_付く区間 = p_区間群.Where(static x => x.A_左 is not null).ToList();
            var l_kmer群 = l_付く区間.SelectMany(x => new[] { x.A_左!, x.A_配列, x.A_右 ?? string.Empty, }).SelectMany(x => MinorPathRescuer.Get_kmer群(x, p_k長)).Distinct(StringComparer.Ordinal).ToList();
            var l_深さ = l_kmer群.Zip(p_深さ計.Get_深さ群(l_kmer群)).ToDictionary(static x => x.First, static x => x.Second.A_合計, StringComparer.Ordinal);
            List<区間> l_結果 = [];
            foreach (var l_区間 in l_付く区間)
            {
                var (l_左, l_中, l_右) = (Get_並び(l_区間.A_左!), Get_並び(l_区間.A_配列), l_区間.A_右 is null ? null : Get_並び(l_区間.A_右));
                var l_続く数 = Get_続く数(l_左, l_中);
                if (l_右 is not null)
                {
                    if (l_続く数 == l_中.Count && Get_続く数([.. l_右.AsEnumerable().Reverse()], [.. l_中.AsEnumerable().Reverse()]) == l_中.Count)
                    {
                        l_結果.Add(l_区間);
                    }
                }
                else if (l_続く数 >= C_延びの最短)
                {
                    l_結果.Add(l_区間 with { A_配列 = l_区間.A_配列[..(l_続く数 + p_k長 - 1)] });
                }
            }

            return l_結果;

            List<double> Get_並び(string p_配列)
            {
                return [.. MinorPathRescuer.Get_kmer群(p_配列, p_k長).Select(x => l_深さ[x])];
            }
        }

        /// <summary>
        /// 直前の深さの中央値に比べて急に落ちる所まで、いくつの k-mer が続くか
        /// </summary>
        /// <param name="p_前">手前の深さ</param>
        /// <param name="p_深さ群">調べる深さ</param>
        /// <returns>続く数</returns>
        internal static int Get_続く数(IReadOnlyList<double> p_前, IReadOnlyList<double> p_深さ群)
        {
            var l_窓 = new Queue<double>(p_前.TakeLast(C_落ち方の窓));
            for (var l_番 = 0; l_番 < p_深さ群.Count; l_番++)
            {
                var l_順 = l_窓.Order().ToList();
                if (l_順.Count > 0 && p_深さ群[l_番] < C_落ち方の下限 * l_順[l_順.Count / 2])
                {
                    return l_番;
                }

                l_窓.Enqueue(p_深さ群[l_番]);
                if (l_窓.Count > C_落ち方の窓)
                {
                    _ = l_窓.Dequeue();
                }
            }

            return p_深さ群.Count;
        }

        /// <summary>
        /// 離れ島のうち、リード対で本体 (か、足すと決めた離れ島) と結ばれるものを選ぶ
        /// </summary>
        /// <param name="p_離れ島">離れ島の配列</param>
        /// <param name="p_本体">結ぶ相手とみる本体の配列</param>
        /// <param name="p_ライブラリ群">リード対のファイル</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>足す離れ島</returns>
        private static List<string> Get_足す離れ島(List<string> p_離れ島, List<string> p_本体, IReadOnlyList<(string A_順リード, string A_逆リード)>? p_ライブラリ群, int p_k長)
        {
            if (p_離れ島.Count == 0 || p_ライブラリ群 is not { Count: > 0 })
            {
                return [];
            }

            var l_錨の長さ = Math.Min(C_錨の長さの上限, p_k長);
            Dictionary<ulong, int> l_錨 = new(KmerComparer.S_共通);
            for (var l_番 = 0; l_番 < p_離れ島.Count; l_番++)
            {
                foreach (var (l_種, _) in Get_種群(p_離れ島[l_番], l_錨の長さ).Concat(Get_種群(Util.V_逆相補(p_離れ島[l_番]), l_錨の長さ)))
                {
                    l_錨[l_種] = l_番;
                }
            }

            // 片方のリードだけが離れ島に乗る対は、相方の塩基列を覚えて、後で本体に探す (本体の側の表は大きくなりうるので作らない)
            var l_対群 = FastqReader.Get_全ペア塩基列(p_ライブラリ群)
                .Chunk(C_まとめる数)
                .AsParallel()
                .AsOrdered()
                .WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数))
                .SelectMany(x => x.Select(y => (A_島1: Get_乗る島(y.A_順リード), A_島2: Get_乗る島(y.A_逆リード), A_対: y)).Where(static y => y.A_島1 != y.A_島2 && y.A_対.A_逆リード.Length > 0).ToList())
                .ToList();
            var l_島どうし = l_対群.Where(static x => x.A_島1 >= 0 && x.A_島2 >= 0).Select(static x => (x.A_島1, x.A_島2)).ToList();
            var l_片方 = l_対群.Where(static x => x.A_島1 < 0 || x.A_島2 < 0).Select(static x => x.A_島1 >= 0 ? (A_島: x.A_島1, A_相方: x.A_対.A_逆リード) : (A_島: x.A_島2, A_相方: x.A_対.A_順リード)).ToList();
            var l_相方の種 = l_片方.Select(x => Get_種群(x.A_相方, l_錨の長さ).Select(static y => y.A_種).ToList()).ToList();
            var l_探す種 = l_相方の種.SelectMany(static x => x).ToHashSet(KmerComparer.S_共通);
            HashSet<ulong> l_見つかった種 = new(KmerComparer.S_共通);
            foreach (var l_配列 in p_本体)
            {
                l_見つかった種.UnionWith(Get_種群(l_配列, l_錨の長さ).Concat(Get_種群(Util.V_逆相補(l_配列), l_錨の長さ)).Select(static x => x.A_種).Where(l_探す種.Contains));
            }

            var l_外へ出る対 = new int[p_離れ島.Count];
            foreach (var l_島 in l_片方.Select(static x => x.A_島).Concat(l_島どうし.SelectMany(static x => new[] { x.A_島1, x.A_島2, })))
            {
                l_外へ出る対[l_島]++;
            }

            var l_本体との対 = new int[p_離れ島.Count];
            for (var l_番 = 0; l_番 < l_片方.Count; l_番++)
            {
                if (l_相方の種[l_番].Any(l_見つかった種.Contains))
                {
                    l_本体との対[l_片方[l_番].A_島]++;
                }
            }

            // 足すと決めた離れ島は、隣の離れ島の結ぶ相手にもなる
            var l_足す = new bool[p_離れ島.Count];
            for (var l_Is変わった = true; l_Is変わった;)
            {
                var l_対の数 = (int[])l_本体との対.Clone();
                foreach (var (l_島1, l_島2) in l_島どうし)
                {
                    l_対の数[l_島1] += l_足す[l_島2] ? 1 : 0;
                    l_対の数[l_島2] += l_足す[l_島1] ? 1 : 0;
                }

                l_Is変わった = false;
                for (var l_番 = 0; l_番 < p_離れ島.Count; l_番++)
                {
                    if (!l_足す[l_番] && l_対の数[l_番] >= C_結ぶ対の下限 && l_対の数[l_番] >= C_結ぶ対の割合 * l_外へ出る対[l_番])
                    {
                        l_足す[l_番] = true;
                        l_Is変わった = true;
                    }
                }
            }

            return [.. p_離れ島.Where((_, i) => l_足す[i])];

            int Get_乗る島(string p_リード)
            {
                foreach (var (l_種, _) in Get_種群(p_リード, l_錨の長さ))
                {
                    if (l_錨.TryGetValue(l_種, out var l_番))
                    {
                        return l_番;
                    }
                }

                return -1;
            }
        }

        #endregion

        #region 内部型

        /// <summary>
        /// 本体の端を引く表
        /// </summary>
        /// <param name="A_始まり">行き止まりの端から内へ向かう向きの、最初の k-mer → unitig の番号</param>
        /// <param name="A_端の配列群">行き止まりの端の配列 (内へ向かう向き)</param>
        /// <param name="A_小片群">両端とも行き止まりの短い unitig</param>
        /// <param name="A_小片のkmer">小片の k-mer (正規向き)</param>
        private sealed record 端の表(Dictionary<string, int> A_始まり, List<string> A_端の配列群, List<string> A_小片群, HashSet<string> A_小片のkmer);

        /// <summary>
        /// 足す候補の、本体の k-mer を含まない区間
        /// </summary>
        /// <param name="A_配列">区間の配列</param>
        /// <param name="A_左">左に付く本体の端の配列 (付かないなら null)</param>
        /// <param name="A_右">右に付く本体の端の配列 (付かないなら null)</param>
        private sealed record 区間(string A_配列, string? A_左, string? A_右);

        #endregion
    }
}
