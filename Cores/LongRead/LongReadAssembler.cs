using System.Globalization;
using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.LongRead;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// Nanopore の長いリードで組み立てる経路 (短いリードの de Bruijn グラフとは別。短いリードがあれば塩基を直すのに使う)
    /// </summary>
    /// <remarks>
    /// 深さの多い側から順に、種のリードを両端へ延ばして配列を作り (<see cref="ContigExtender"/>)、
    /// 通して読んだリードのない所では切り、リードの多数決で磨いてから (<see cref="ConsensusPolisher"/>)、
    /// 分子の端の積み上がりで形を決める (<see cref="LongReadTopology"/>)。どの配列にも当たらないリードが残れば次の種を取る。
    /// 近い株が混ざっていれば (<see cref="StrainPhaser"/>)、少ない方の株のリードを外して組み直し、外したリードの違う所は別の配列として書く。
    /// </remarks>
    internal static class LongReadAssembler
    {
        #region 定数

        /// <summary>
        /// 書き出す配列の長さの下限
        /// </summary>
        private const int C_配列の長さの下限 = 1000;

        /// <summary>
        /// 書き出す配列の平均の深さの下限
        /// </summary>
        private const double C_深さの下限 = 5D;

        /// <summary>
        /// 混入を疑う、本体に対する相対深さの上限
        /// </summary>
        private const double C_混入の相対深さ = 0.2D;

        /// <summary>
        /// 配列の数の上限
        /// </summary>
        private const int C_配列の数の上限 = 50;

        /// <summary>
        /// 種を試す回数の上限
        /// </summary>
        private const int C_種の試行の上限 = 300;

        /// <summary>
        /// 組み直しの後も配列が残っているとみなすのに要る、組み直した配列に含まれる割合
        /// </summary>
        private const double C_残るとみなす割合 = 0.5D;

        /// <summary>
        /// 磨き直しで、深い方の配列と区別できないとみなす当たりの得点の割合
        /// </summary>
        private const double C_区別できない得点の割合 = 0.97D;

        /// <summary>
        /// 通して読んだとみなす、位置の前後の長さ
        /// </summary>
        private const int C_通しの余白 = 200;

        /// <summary>
        /// 繋がりを認めるのに要る、通して読んだリードの数
        /// </summary>
        private const int C_通しの下限 = 2;

        /// <summary>
        /// 磨きに使う深さの上限
        /// </summary>
        private const int C_磨きの深さ = 200;

        /// <summary>
        /// 磨きの回数
        /// </summary>
        private const int C_磨きの回数 = 4;

        /// <summary>
        /// 環を解析するとき、継ぎ目を跨ぐリードのために先頭を末尾に足す長さ
        /// </summary>
        private const int C_環の足し = 30000;

        /// <summary>
        /// 5' 端が分子の端とみなせる、リードの端の並ばない塩基の上限
        /// </summary>
        private const int C_端の余りの上限 = 60;

        /// <summary>
        /// 少ない方の株のリードを外して組み直す回数の上限 (株が 3 つ以上なら 1 回では分かれない)
        /// </summary>
        private const int C_組み直しの上限 = 3;

        /// <summary>
        /// 組み直して本体が途切れたとみなす、組み直した最長の配列の、前の本体に対する長さの割合 (これより短いとき)
        /// </summary>
        private const double C_途切れたとみなす割合 = 0.8D;

        /// <summary>
        /// 2 回目より後の組み直しをするのに要る、ブロックの違いの数 (残った数か所の違いで組み直すと、かえって切れることがある)
        /// </summary>
        private const int C_組み直しを続ける違いの下限 = 10;

        /// <summary>
        /// 少数側の配列を磨くときに、違いの外に含める長さ
        /// </summary>
        private const int C_少数側の脇 = 500;

        /// <summary>
        /// 少数側の配列に残す、違いの外の長さ
        /// </summary>
        private const int C_少数側に残す脇 = 100;

        /// <summary>
        /// 少数側の配列を書くのに要る、並ぶリードの深さ
        /// </summary>
        private const int C_少数側の深さの下限 = 3;

        /// <summary>
        /// どちらの株が多いか決まらないとみなす、少数側の割合の下限
        /// </summary>
        private const double C_同点の割合 = 0.4D;

        /// <summary>
        /// リードを切り分けて組み直すために、組むのを途中でやめる継ぎ目の数
        /// </summary>
        private const int C_継ぎ目の数の上限 = 30;

        /// <summary>
        /// 前に書いた少数側と同じとみなす、書いた違いに含まれる違いの割合
        /// </summary>
        private const double C_書いた違いの割合 = 0.8D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 組み立てて unitigs.fasta に書き出す
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">出力先</param>
        public static void V_組み立て(Parameters p_引数, string p_一時ディレクトリ)
        {
            var l_配列群 = p_引数.A_Isアンプリコンの長いリード ? Get_アンプリコンの配列群(p_引数) : Get_読み込んで組んだ配列群(p_引数);
            if (p_引数.A_ライブラリ群.Count > 0)
            {
                // 同じ試料の短いリードがあれば、組み上げた配列の塩基だけを直す (繋がり・本数・形は変えない)
                using (new StageTimer("short read correction"))
                {
                    var l_短いリード = FastqReader.Get_全ペア塩基列(p_引数.A_ライブラリ群)
                        .SelectMany(static x => new[] { x.A_順リード, x.A_逆リード })
                        .Where(static x => x.Length > 0);
                    l_配列群 = ShortReadCorrector.Get_直した配列群(l_配列群, l_短いリード, p_引数.A_スレッド数);
                }
            }

            var l_出力パス = ContigFileWriter.Get_書き出したパス(l_配列群, p_一時ディレクトリ);

            ResultReporter.V_出力_まとめ(l_配列群, l_出力パス, 0);
        }

        /// <summary>
        /// 配列を深さと長さの大きい順に返し、近い株が混ざっていれば少数側の配列を後ろに足す
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <returns>形と相対深さを決めた配列</returns>
        public static List<形を決めた配列> Get_配列群(LongReadSet p_集まり)
        {
            return Get_配列群(p_集まり, Get_組み上げた配列群(p_集まり));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 近い株が混ざっていれば分けて、少数側の配列を後ろに足す
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_組み上げた">すべてのリードで組み上げた配列</param>
        /// <returns>形と相対深さを決めた配列</returns>
        private static List<形を決めた配列> Get_配列群(LongReadSet p_集まり, List<形を決めた配列> p_組み上げた)
        {
            var l_結果 = p_組み上げた;
            var l_使う集まり = p_集まり;
            var l_番号群 = Enumerable.Range(0, p_集まり.A_リード群.Count).ToArray();
            List<int[]> l_外した群 = [];
            // 組み直すと無くなる、少ない株のリードでできた配列 (そのまま書き出す)
            List<形を決めた配列> l_残した配列群 = [];
            for (var l_回 = 0; l_回 < C_組み直しの上限; l_回++)
            {
                List<違いのブロック> l_ブロック群;
                using (new StageTimer("long read phasing"))
                {
                    l_ブロック群 = StrainPhaser.Get_ブロック群(l_使う集まり, l_結果);
                }

                if (l_回 > 0)
                {
                    _ = l_ブロック群.RemoveAll(static x => x.A_位置群.Length < C_組み直しを続ける違いの下限);
                }

                var l_少数 = Get_少数側のリード(l_ブロック群);
                if (l_少数.Count == 0)
                {
                    break;
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 株が混ざっているとみて、少ない方の株のリード {l_少数.Count:N0} 本を外して組み直す (違い {l_ブロック群.Sum(static x => x.A_位置群.Length):N0} か所、ブロック {l_ブロック群.Count})"));
                int[] l_残す番号群 = [.. l_番号群.Where((_, x) => !l_少数.Contains(x))];
                var l_残す集まり = p_集まり.Get_一部(l_残す番号群);
                var l_組み直した = Get_途切れずに組み直した配列群(l_残す集まり, l_結果[0]);
                if (!Is配列が残る(l_使う集まり, l_結果, l_組み直した, l_少数, out var l_無くなる配列群))
                {
                    // 深さの少ない別の種の配列に違いが見つかると、少ないリードを外しただけでその配列が組めなくなることがある
                    Logger.V_出力_そのまま("[Info] 組み直すと配列が失われるので、組み直さない");
                    break;
                }

                l_残した配列群.AddRange(l_無くなる配列群);
                l_外した群.Add([.. l_少数.Select(x => l_番号群[x])]);
                l_番号群 = l_残す番号群;
                l_使う集まり = l_残す集まり;
                l_結果 = l_組み直した;
            }

            // 最初に組んだ配列が途切れていると、その外にあったリードは違いを読んでおらず、少ない株のリードが残る。
            // 残ったリードは 2 つの株で並びの違う所の多数決を割り、そこで本体が切れるので、切れていれば全てのリードを当てて分け直す。
            // 閉じている本体は触らない (外すリードを変えると、かえって閉じなくなることがある)
            if (l_外した群.Count > 0 && l_結果 is [{ A_形: 配列の形.断片 }, ..])
            {
                List<違いのブロック> l_ブロック群;
                using (new StageTimer("long read phasing"))
                {
                    l_ブロック群 = StrainPhaser.Get_ブロック群(p_集まり, l_結果);
                }

                var l_少数 = Get_少数側のリード(l_ブロック群);
                int[] l_分け残し = [.. l_番号群.Where(l_少数.Contains)];
                if (l_分け残し.Length > 0)
                {
                    int[] l_残す番号群 = [.. l_番号群.Where(x => !l_少数.Contains(x))];
                    var l_残す集まり = p_集まり.Get_一部(l_残す番号群);
                    var l_組み直した = Get_組み上げた配列群(l_残す集まり);
                    if (l_組み直した is [{ A_形: not 配列の形.断片 }, ..] && Is配列が残る(p_集まり, l_結果, l_組み直した, l_少数, out var l_無くなる配列群))
                    {
                        Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 分け残した少ない方の株のリード {l_分け残し.Length:N0} 本を外すと本体が閉じるので、組み直した方を使う"));
                        l_残した配列群.AddRange(l_無くなる配列群);
                        // 同じ株の残りなので、最初に外した群に入れる
                        l_外した群[0] = [.. l_外した群[0].Concat(l_分け残し).Order()];
                        l_番号群 = l_残す番号群;
                        l_使う集まり = l_残す集まり;
                        l_結果 = l_組み直した;
                    }
                }
            }

            l_結果 = Get_磨き直した配列群(l_使う集まり, l_結果);
            if (l_外した群.Count == 0)
            {
                return l_結果;
            }

            // 残した配列は、本体の配列の後ろ、少数側の配列の前に書く
            var l_足した配列群 = Get_少数側を足した配列群(p_集まり, l_番号群, l_外した群, l_結果);
            l_足した配列群.InsertRange(l_結果.Count, l_残した配列群.Select((x, i) => x with { A_混入 = x.A_混入! with { A_成分番号 = l_結果.Count + i + 1 } }));
            return l_足した配列群;
        }

        /// <summary>
        /// 長いリードを読み込んで組み立てる
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <returns>配列</returns>
        private static List<形を決めた配列> Get_読み込んで組んだ配列群(Parameters p_引数)
        {
            LongReadSet l_集まり;
            List<byte[]> l_短いリード群;
            double l_長い割合;
            double l_短い割合;
            using (new StageTimer("long read load"))
            {
                (var l_リード群, l_長い割合, l_短いリード群, l_短い割合) = LongReadLoader.Get_長短のリード群(p_引数.A_長リードのパス);
                l_集まり = new LongReadSet(ConcatemerFilter.Get_連なりを除いたリード群(l_リード群, LongReadLoader.C_長さの下限, p_引数.A_スレッド数), p_引数.A_スレッド数);
                l_短いリード群 = ConcatemerFilter.Get_連なりを除いたリード群(l_短いリード群, LongReadLoader.C_短いリードの長さの下限, p_引数.A_スレッド数);
            }

            List<byte[]> l_継ぎ目群 = [];
            var l_組み上げた = Get_組み上げた配列群(l_集まり, C_配列の長さの下限, l_継ぎ目群);
            if (ChimericReadSplitter.Get_共通のkmer群(l_継ぎ目群) is { Count: > 0 } l_共通)
            {
                // 端どうしがくっついたリードが多いので、切り分けてから組み直す。下限より短くなった分は短い分節を組む側へ回す
                List<byte[]> l_切り分けた = [.. l_集まり.A_リード群.Concat(l_短いリード群).AsParallel().AsOrdered().WithDegreeOfParallelism(p_引数.A_スレッド数)
                    .SelectMany(x => ChimericReadSplitter.Get_切り分けたリード(x, l_共通)).Where(static x => x.Length >= LongReadLoader.C_短いリードの長さの下限)];
                var l_前の本数 = l_集まり.A_リード群.Count + l_短いリード群.Count;
                l_集まり = new LongReadSet([.. l_切り分けた.Where(static x => x.Length >= LongReadLoader.C_長さの下限)], p_引数.A_スレッド数) { A_Is継ぎ目で切る = true };
                l_短いリード群 = [.. l_切り分けた.Where(static x => x.Length < LongReadLoader.C_長さの下限)];
                l_組み上げた = null;
                var l_文 = FormattableString.Invariant($"[Warning] 別々の分子が端どうしでくっついたリードが多い。継ぎ目 {l_継ぎ目群.Count:N0} か所に共通の配列でリードを切り分けて組み直す ({l_前の本数:N0} → {l_切り分けた.Count:N0} 本)");
                Logger.V_出力_そのまま(l_文);
                Logger.V_出力_画面だけ(l_文);
            }

            var l_配列群 = Get_配列群(l_集まり, l_組み上げた ?? Get_組み上げた配列群(l_集まり));
            using (new StageTimer("short segments"))
            {
                return SegmentRescuer.Get_印を外した配列群(EndTagTrimmer.Get_端を落とした配列群(ShortSegmentAssembler.Get_短い分節を足した配列群(l_配列群, l_集まり, l_長い割合, l_短いリード群, l_短い割合, p_引数.A_スレッド数)));
            }
        }

        /// <summary>
        /// 長いリードを読み込んで、タイル状のアンプリコンとして組み立てる
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <returns>配列</returns>
        private static List<形を決めた配列> Get_アンプリコンの配列群(Parameters p_引数)
        {
            List<プライマー> l_プライマー群 = p_引数.A_プライマーのパス.Length > 0 ? PrimerReader.Get_プライマー群(p_引数.A_プライマーのパス) : [];
            List<byte[]> l_リード群;
            using (new StageTimer("long read load"))
            {
                l_リード群 = LongReadLoader.Get_リード群(p_引数.A_長リードのパス, p_長さの下限: AmpliconAssembler.C_リードの長さの下限);
            }

            return AmpliconAssembler.Get_配列群(l_リード群, l_プライマー群, p_引数.A_スレッド数);
        }

        /// <summary>
        /// リードから配列を組み上げる
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_長さの下限">作る配列の長さの下限</param>
        /// <returns>形と相対深さを決めた配列</returns>
        internal static List<形を決めた配列> Get_組み上げた配列群(LongReadSet p_集まり, int p_長さの下限 = C_配列の長さの下限)
        {
            return Get_組み上げた配列群(p_集まり, p_長さの下限, null) ?? [];
        }

        /// <summary>
        /// 少ない株のリードを外して組み直す。本体が途切れたら、前の本体を最初の種にする
        /// </summary>
        /// <remarks>
        /// 途中の抜けた株が混ざっていると、抜けた所の端でリードの続き方が割れ、延長がそこで止まる。
        /// 前の本体は、その所をまたぐリードを種にして組めていたので、残ったリードで磨き直して使う。
        /// </remarks>
        /// <param name="p_残す集まり">残したリード</param>
        /// <param name="p_前の本体">組み直す前の本体</param>
        /// <returns>形と相対深さを決めた配列</returns>
        private static List<形を決めた配列> Get_途切れずに組み直した配列群(LongReadSet p_残す集まり, 形を決めた配列 p_前の本体)
        {
            var l_組み直した = Get_組み上げた配列群(p_残す集まり);
            var l_最長 = l_組み直した.Select(static x => x.A_配列.Length).DefaultIfEmpty().Max();
            if (l_最長 >= C_途切れたとみなす割合 * p_前の本体.A_配列.Length)
            {
                return l_組み直した;
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 組み直すと本体が途切れる (最長 {p_前の本体.A_配列.Length:N0} → {l_最長:N0} bp) ので、前の本体を種にして組み直す"));
            // 形を決められなかった環も、1 周の配列のまま持っている
            var l_種 = (LongSequence.Get_符号列(p_前の本体.A_配列), p_前の本体.A_形 is 配列の形.環状 or 配列の形.保留);
            var l_種から = Get_組み上げた配列群(p_残す集まり, C_配列の長さの下限, null, l_種) ?? [];
            return l_種から.Any(x => x.A_配列.Length > l_最長) ? l_種から : l_組み直した;
        }

        /// <summary>
        /// リードから配列を組み上げる。別々の分子の継ぎ目が多ければ、途中でやめる
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_長さの下限">作る配列の長さの下限</param>
        /// <param name="p_継ぎ目群">見つけた継ぎ目の前後の配列を足す先 (null なら集めず、途中でもやめない)</param>
        /// <param name="p_最初の種">最初に使う、延ばし終えた配列と、環か (null ならリードから選ぶ)</param>
        /// <returns>形と相対深さを決めた配列、途中でやめたら null</returns>
        internal static List<形を決めた配列>? Get_組み上げた配列群(LongReadSet p_集まり, int p_長さの下限, List<byte[]>? p_継ぎ目群, (byte[] A_配列, bool A_Is環)? p_最初の種 = null)
        {
            var l_extender = new ContigExtender(p_集まり);
            var l_説明済み = new bool[p_集まり.A_リード群.Count];
            List<(形を決めた配列 A_配列, double A_深さ)> l_結果 = [];
            for (var l_試行 = 0; l_試行 < C_種の試行の上限 && l_結果.Count < C_配列の数の上限; l_試行++)
            {
                byte[] l_延ばした;
                bool l_Is環;
                if (l_試行 == 0 && p_最初の種 is { } l_最初)
                {
                    (l_延ばした, l_Is環) = l_最初;
                }
                else
                {
                    if (Get_種の番号(p_集まり, l_説明済み) is not { } l_種の番号)
                    {
                        break;
                    }

                    l_説明済み[l_種の番号] = true;
                    if (Get_支持される区間(p_集まり, l_種の番号, p_長さの下限) is not { } l_種)
                    {
                        continue;
                    }

                    // 既に作った配列の中の種からは延ばさない (同じ配列を作り直さない)
                    if (Is既出(l_種, l_結果))
                    {
                        continue;
                    }

                    using (new StageTimer("long read extension"))
                    {
                        (l_延ばした, l_Is環) = l_extender.Get_延ばした配列(l_種, x => Is既出(x, l_結果));
                    }
                }

                var l_断片群 = Get_切り分けた断片(p_集まり, l_延ばした, l_Is環, p_長さの下限, p_継ぎ目群);
                if (p_継ぎ目群?.Count >= C_継ぎ目の数の上限)
                {
                    return null;
                }

                foreach (var (l_断片, l_Is断片は環) in l_断片群)
                {
                    if (l_断片.Length < p_長さの下限 || Is既出(l_断片, l_結果))
                    {
                        V_説明済みにする(p_集まり, l_断片, l_Is断片は環, l_説明済み);
                        continue;
                    }

                    byte[] l_磨いた;
                    using (new StageTimer("long read polishing"))
                    {
                        l_磨いた = Get_磨いた配列(p_集まり, l_断片, l_Is断片は環);
                    }

                    if (!l_Is断片は環 && FoldbackTrimmer.Get_折り返しを除いた配列(l_磨いた) is { } l_除いた)
                    {
                        Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 端で逆向きに折り返した {l_磨いた.Length - l_除いた.Length:N0} bp を除いた ({l_磨いた.Length:N0} → {l_除いた.Length:N0} bp)"));
                        l_磨いた = l_除いた;
                        if (l_磨いた.Length < p_長さの下限)
                        {
                            V_説明済みにする(p_集まり, l_磨いた, false, l_説明済み);
                            continue;
                        }
                    }

                    var (l_配列, l_深さ) = Get_形を決めた配列(p_集まり, l_磨いた, l_Is断片は環);
                    V_説明済みにする(p_集まり, l_磨いた, l_Is断片は環, l_説明済み);
                    // 磨く前は誤りが多くて重なりを見落とすことがあるので、磨いた後にもう一度確かめる
                    if (Is既出(LongSequence.Get_符号列(l_配列.A_配列), l_結果))
                    {
                        continue;
                    }

                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 配列 {l_配列.A_配列.Length:N0} bp を作った (環に閉じた: {(l_Is断片は環 ? "はい" : "いいえ")}、平均の深さ {l_深さ:F1})"));
                    if (l_深さ >= C_深さの下限)
                    {
                        l_結果.Add((l_配列, l_深さ));
                    }
                }
            }

            // 鎖で割れた塩基と欠けた塩基は、配列の切り方や形、次の種の選び方が変わらないよう、すべて組み上げた後に直す。
            // 混入を疑う浅い配列は、割れが多くても正しく直せたか確かめられていないので、直さない
            var l_印を付けた = Get_印を付けた配列群(l_結果);
            return [.. l_印を付けた.Select(x => x.A_混入!.A_Is混入の疑い ? x : Get_塩基を直した配列(p_集まり, x))];
        }

        /// <summary>
        /// リードの同じ部分を、いちばんよく当たる配列だけに割り当てる (継ぎ目を跨ぐリードは両方の配列に入る)
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列群">組み上げた配列 (深さと長さの大きい順)</param>
        /// <param name="p_区別できない割合">前の配列の当たりの得点がこの割合以上なら、前の配列に割り当てる (1 なら同点だけ)</param>
        /// <returns>配列ごとの当てる対象と、割り当てた当たり</returns>
        internal static (byte[][] A_対象群, List<ReadMapping>[] A_当たり群) Get_割り当てた当たり群(LongReadSet p_集まり, IReadOnlyList<形を決めた配列> p_配列群, double p_区別できない割合 = 1D)
        {
            var l_対象群 = new byte[p_配列群.Count][];
            var l_当たり群 = new List<ReadMapping>[p_配列群.Count][];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                l_対象群[l_番号] = Get_当てる対象(LongSequence.Get_符号列(p_配列群[l_番号].A_配列), p_配列群[l_番号].A_形 == 配列の形.環状);
                l_当たり群[l_番号] = p_集まり.Get_当たり群(l_対象群[l_番号]);
            }

            var l_使う = Enumerable.Range(0, p_配列群.Count).Select(static _ => new List<ReadMapping>()).ToArray();
            for (var l_リード = 0; l_リード < p_集まり.A_リード群.Count; l_リード++)
            {
                List<(int A_配列, ReadMapping A_当たり)> l_候補 = [];
                for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
                {
                    l_候補.AddRange(l_当たり群[l_番号][l_リード].Select(x => (l_番号, x)));
                }

                List<ReadMapping> l_取った = [];
                foreach (var (l_番号, l_当たり) in l_候補.OrderByDescending(static x => x.A_当たり.A_得点).ThenBy(static x => x.A_配列))
                {
                    if (!Is重ならない(l_当たり, l_取った))
                    {
                        continue;
                    }

                    // 得点が僅かに低いだけの前の (深い) 配列の当たりがあれば、そちらに割り当てる
                    var (l_先, l_先の当たり) = l_候補
                        .Where(x => x.A_配列 < l_番号 && x.A_当たり.A_得点 >= p_区別できない割合 * l_当たり.A_得点
                            && !Is重ならない(x.A_当たり, [l_当たり]) && Is重ならない(x.A_当たり, l_取った))
                        .OrderBy(static x => x.A_配列).ThenByDescending(static x => x.A_当たり.A_得点)
                        .DefaultIfEmpty((l_番号, l_当たり)).First();
                    l_取った.Add(l_先の当たり);
                    l_使う[l_先].Add(l_先の当たり);
                }
            }

            return (l_対象群, l_使う);
        }

        /// <summary>
        /// 当たるリードの半分より多くがほかの配列によく当たる配列は、それを除いて磨き直す
        /// </summary>
        /// <remarks>
        /// 似た区間を持つ別の種が混ざると、深い方の種のリードが浅い方の配列の塩基を書き換えるため。
        /// 浅い方の配列のその区間は深い種の塩基になっていることがあり、深い種のリードがどちらにもほぼ同じに当たるので、
        /// 得点の差が僅かなら深い方に割り当てる (塩基 1 つの違いで、割り当てがまとめて入れ替わらないように)。
        /// 株を分けた後に行う (株の混ざった途中の配列どうしでリードを取り合うと、分け方が変わる)。
        /// </remarks>
        /// <param name="p_集まり">組み上げに使ったリード</param>
        /// <param name="p_配列群">組み上げた配列</param>
        /// <returns>磨き直した配列 (混入を疑う配列はそのまま)</returns>
        private static List<形を決めた配列> Get_磨き直した配列群(LongReadSet p_集まり, List<形を決めた配列> p_配列群)
        {
            var (l_対象群, l_当たり群) = Get_割り当てた当たり群(p_集まり, p_配列群, C_区別できない得点の割合);
            return [.. p_配列群.Select((x, i) =>
            {
                if (x.A_混入 is { A_Is混入の疑い: true })
                {
                    return x;
                }

                var l_使う = l_当たり群[i].Select(static y => y.A_リード).Distinct().Order().ToArray();
                var l_除く数 = p_集まり.Get_当たり群(l_対象群[i]).Count(static y => y.Count > 0) - l_使う.Length;
                if (l_除く数 <= l_使う.Length)
                {
                    return x;
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 配列 {i + 1}: ほかの配列によく当たるリード {l_除く数:N0} 本を除いて磨き直す (残り {l_使う.Length:N0} 本)"));
                var l_一部 = p_集まり.Get_一部(l_使う);
                var l_磨いた = Get_磨いた配列(l_一部, LongSequence.Get_符号列(x.A_配列), x.A_形 == 配列の形.環状, p_Is端を足す: false);
                return Get_塩基を直した配列(l_一部, x with { A_配列 = LongSequence.Get_文字列(l_磨いた) });
            })];
        }

        /// <summary>
        /// どれかのブロックで、少ない方の側に寄ったリード
        /// </summary>
        /// <remarks>
        /// 2 つの側の数が近いブロックは、どちらを少ない側にするかを、大きいブロックと共有するリードに合わせる
        /// (配列やブロックごとに別々に選ぶと、残るリードが株を跨いで入れ替わり、組み直しが切れる)。
        /// </remarks>
        /// <param name="p_ブロック群">ブロック</param>
        /// <returns>リードの番号</returns>
        private static HashSet<int> Get_少数側のリード(List<違いのブロック> p_ブロック群)
        {
            // 同数なら配列の塩基に合う側を残す
            Dictionary<int, int> l_票 = [];
            foreach (var l_ブロック in p_ブロック群.OrderByDescending(static x => x.A_票.Count))
            {
                var l_符号 = l_ブロック.A_他側の数 <= l_ブロック.A_親側の数 ? -1 : 1;
                if (Math.Min(l_ブロック.A_親側の数, l_ブロック.A_他側の数) >= C_同点の割合 * (l_ブロック.A_親側の数 + l_ブロック.A_他側の数))
                {
                    var l_揃い = l_ブロック.A_票.Sum(x => (long)Math.Sign(l_票.GetValueOrDefault(x.A_リード)) * x.A_差);
                    l_符号 = l_揃い == 0 ? l_符号 : Math.Sign(l_揃い);
                }

                foreach (var (l_リード, l_差) in l_ブロック.A_票)
                {
                    l_票[l_リード] = l_票.GetValueOrDefault(l_リード) + (l_符号 * l_差);
                }
            }

            return [.. l_票.Where(static x => x.Value > 0).Select(static x => x.Key)];
        }

        /// <summary>
        /// 外したリードの群ごとに、残ったリードと合わせてブロックを探し直し、もう一方の側のリードで磨いた少数側の配列を後ろに足す
        /// </summary>
        /// <param name="p_集まり">すべてのリード</param>
        /// <param name="p_残り">組み上げに使ったリードの番号</param>
        /// <param name="p_外した群">組み直しごとに外したリードの番号</param>
        /// <param name="p_配列群">組み上げた配列</param>
        /// <returns>少数側を足した配列</returns>
        private static List<形を決めた配列> Get_少数側を足した配列群(LongReadSet p_集まり, int[] p_残り, List<int[]> p_外した群, List<形を決めた配列> p_配列群)
        {
            var l_少数側の数 = new int[p_配列群.Count];
            var l_割合の合計 = new double[p_配列群.Count];
            List<形を決めた配列> l_少数側群 = [];
            var l_書いた違い = p_配列群.Select(static _ => new HashSet<(int, string)>()).ToArray();
            var l_違う位置 = p_配列群.Select(static _ => new SortedSet<int>()).ToArray();
            var l_ブロック番号 = 0;
            foreach (var l_外した in p_外した群)
            {
                var l_合わせた = p_集まり.Get_一部([.. p_残り.Concat(l_外した).Order()]);
                foreach (var l_ブロック in StrainPhaser.Get_ブロック群(l_合わせた, p_配列群))
                {
                    var l_他側 = l_ブロック.A_票.Where(static x => x.A_差 < 0).Select(static x => x.A_リード).ToArray();
                    var l_他側の長さ = l_他側.Sum(x => (long)l_合わせた.A_リード群[x].Length);
                    var l_割合 = l_他側の長さ / (double)l_ブロック.A_票.Sum(x => (long)l_合わせた.A_リード群[x.A_リード].Length);
                    var l_親 = l_ブロック.A_配列番号;
                    var l_足した = false;
                    l_違う位置[l_親].UnionWith(l_ブロック.A_位置群);
                    foreach (var (l_配列, l_違い, l_種類) in Get_少数側の配列群(l_合わせた.Get_一部(l_他側), p_配列群[l_親].A_配列, l_ブロック.A_位置群))
                    {
                        l_違う位置[l_親].UnionWith(l_違い.Select(static x => x.A_位置));

                        // 前の組で書いた違いがほとんどなら、同じ株を分け残した分なので書かない
                        if (l_違い.Count(l_書いた違い[l_親].Contains) >= C_書いた違いの割合 * l_違い.Count)
                        {
                            continue;
                        }

                        l_書いた違い[l_親].UnionWith(l_違い);
                        l_ブロック番号 += l_足した ? 0 : 1;
                        var l_印 = new 少数側の印(l_親 + 1, l_違い[0].A_位置 + 1, l_割合, l_種類, A_相のブロック: l_ブロック番号, A_Is同点: l_割合 >= C_同点の割合);
                        l_少数側群.Add(new 形を決めた配列(l_配列, 配列の形.断片) { A_少数側 = l_印 });
                        l_少数側の数[l_親]++;
                        l_足した = true;
                    }

                    if (l_足した)
                    {
                        l_割合の合計[l_親] += l_割合;
                        Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] ブロック {l_ブロック番号}: 配列 {l_親 + 1} の違い {l_ブロック.A_位置群.Length:N0} か所を、多い方 {l_ブロック.A_親側の数:N0} 本・少ない方 {l_ブロック.A_他側の数:N0} 本に分けた (割合 {l_割合:F3})"));
                    }
                }
            }

            return [.. p_配列群.Select((x, i) => x with { A_少数側の数 = l_少数側の数[i], A_少数側の割合の合計 = l_割合の合計[i], A_株の違う位置群 = [.. l_違う位置[i]] }), .. l_少数側群];
        }

        /// <summary>
        /// もう一方の側のリードで、違いのある区間を磨き直した配列を返す
        /// </summary>
        /// <param name="p_集まり">もう一方の側のリード</param>
        /// <param name="p_親">親の配列</param>
        /// <param name="p_違いの位置">ブロックの違いの位置 (昇順)</param>
        /// <returns>親と違う配列と、親の上の違い (位置の順) と、違いの種類 (リードが途切れれば分ける)</returns>
        private static List<(string A_配列, List<(int A_位置, string A_塩基)> A_違い, 泡の種類 A_種類)> Get_少数側の配列群(LongReadSet p_集まり, string p_親, int[] p_違いの位置)
        {
            var l_始まり = Math.Max(0, p_違いの位置[0] - C_少数側の脇);
            var l_終わり = Math.Min(p_親.Length, p_違いの位置[^1] + 1 + C_少数側の脇);
            var l_区間 = LongSequence.Get_符号列(p_親[l_始まり..l_終わり]);
            var l_磨いた = Get_磨いた配列(p_集まり, l_区間, p_Is環: false, p_Is端を足す: false);

            // リードの並ぶ深さが足りない所は、親の塩基が残るので除く
            var l_差分 = new int[l_磨いた.Length + 1];
            foreach (var l_当たり in p_集まり.Get_当たり群(l_磨いた).SelectMany(Get_主な当たり))
            {
                l_差分[l_当たり.A_対象開始]++;
                l_差分[Math.Min(l_磨いた.Length, l_当たり.A_対象終了)]--;
            }

            List<(string A_配列, List<(int A_位置, string A_塩基)> A_違い, 泡の種類 A_種類)> l_結果 = [];
            var l_深さ = 0;
            var l_から = -1;
            for (var l_位置 = 0; l_位置 <= l_磨いた.Length; l_位置++)
            {
                l_深さ += l_差分[l_位置];
                if (l_深さ >= C_少数側の深さの下限 && l_位置 < l_磨いた.Length)
                {
                    l_から = l_から < 0 ? l_位置 : l_から;
                    continue;
                }

                if (l_から >= 0 && l_位置 - l_から >= C_少数側に残す脇)
                {
                    var l_直した = Get_塩基を直した配列(p_集まり, new 形を決めた配列(LongSequence.Get_文字列(l_磨いた.AsSpan(l_から, l_位置 - l_から)), 配列の形.断片));
                    if (Get_違う所(l_区間, LongSequence.Get_符号列(l_直した.A_配列)) is { } l_違い)
                    {
                        l_結果.Add((l_直した.A_配列[l_違い.A_から..l_違い.A_まで], [.. l_違い.A_違い.Select(x => (l_始まり + x.A_位置, x.A_塩基))], l_違い.A_種類));
                    }
                }

                l_から = -1;
            }

            return l_結果;
        }

        /// <summary>
        /// 親の区間に並べて、違いのある範囲と種類を返す
        /// </summary>
        /// <param name="p_親">親の区間</param>
        /// <param name="p_子">磨き直した配列</param>
        /// <returns>子の残す範囲、親の区間の上の違いと子の塩基、違いの種類。違いがなければ null</returns>
        private static (int A_から, int A_まで, List<(int A_位置, string A_塩基)> A_違い, 泡の種類 A_種類)? Get_違う所(byte[] p_親, byte[] p_子)
        {
            var l_当たり = new MinimizerIndex(p_親).Get_当たり群(0, Minimizer.Get_目印群(p_子), p_子.Length).FirstOrDefault(static x => !x.A_Is逆);
            if (l_当たり is null)
            {
                return null;
            }

            var l_並び = ReadAligner.Get_整列(p_親, p_子, l_当たり);
            List<(int A_位置, string A_塩基)> l_違い = [];
            var (l_置換の数, l_最初の子, l_最後の子) = (0, 0, 0);
            for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
            {
                var l_位置 = l_並び.A_対象開始 + l_列;
                var l_始まり = l_並び.A_位置群[l_列];
                var l_長さ = l_並び.A_位置群[l_列 + 1] - l_始まり;
                if (l_長さ == 1 && p_子[l_始まり] == p_親[l_位置])
                {
                    continue;
                }

                l_最初の子 = l_違い.Count == 0 ? l_始まり : l_最初の子;
                l_違い.Add((l_位置, LongSequence.Get_文字列(p_子.AsSpan(l_始まり, l_長さ))));
                l_置換の数 += l_長さ == 1 ? 1 : 0;
                l_最後の子 = l_始まり + l_長さ;
            }

            return l_違い.Count == 0
                ? null
                : (Math.Max(0, l_最初の子 - C_少数側に残す脇), Math.Min(p_子.Length, l_最後の子 + C_少数側に残す脇), l_違い, l_違い.Count == 1 && l_置換の数 == 1 ? 泡の種類.置換 : 泡の種類.その他);
        }

        /// <summary>
        /// 深さの多い順に並べ、相対深さと混入の印を付ける
        /// </summary>
        /// <param name="p_配列群">配列と平均の深さ</param>
        /// <returns>印を付けた配列</returns>
        private static List<形を決めた配列> Get_印を付けた配列群(List<(形を決めた配列 A_配列, double A_深さ)> p_配列群)
        {
            var l_順 = p_配列群.OrderByDescending(static x => x.A_深さ * x.A_配列.A_配列.Length).ToList();
            List<形を決めた配列> l_結果 = [];
            for (var l_番号 = 0; l_番号 < l_順.Count; l_番号++)
            {
                var l_相対深さ = l_順[l_番号].A_深さ / l_順[0].A_深さ;
                var l_Is混入 = l_相対深さ < C_混入の相対深さ;
                l_結果.Add(l_順[l_番号].A_配列 with { A_混入 = new 混入の判定(l_番号 + 1, l_相対深さ, l_Is混入, !l_Is混入) });
            }

            return l_結果;
        }

        /// <summary>
        /// 次の種にするリードを選ぶ (残りのリードの主な深さに合う、長めのリード。最長の 1 割はキメラや連結体が多いので後に回す)
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_説明済み">どれかの配列で説明できたリード</param>
        /// <returns>リードの番号、残りがなければ null</returns>
        private static int? Get_種の番号(LongReadSet p_集まり, bool[] p_説明済み)
        {
            var l_残り = Enumerable.Range(0, p_説明済み.Length).Where(x => !p_説明済み[x]).ToList();
            if (l_残り.Count < C_深さの下限)
            {
                return null;
            }

            var l_深さ順 = l_残り.OrderBy(x => p_集まり.A_深さ群[x]).ThenBy(static x => x).ToList();
            var l_半分 = l_残り.Sum(x => (long)p_集まり.A_リード群[x].Length) / 2;
            var l_累計 = 0L;
            var l_主な深さ = 0;
            foreach (var l_番 in l_深さ順)
            {
                l_累計 += p_集まり.A_リード群[l_番].Length;
                if (l_累計 >= l_半分)
                {
                    l_主な深さ = p_集まり.A_深さ群[l_番];
                    break;
                }
            }

            var l_候補 = l_残り.Where(x => p_集まり.A_深さ群[x] >= l_主な深さ / 2 && p_集まり.A_深さ群[x] <= 2 * l_主な深さ)
                .OrderByDescending(x => p_集まり.A_リード群[x].Length).ThenBy(static x => x).ToList();
            return l_候補.Count == 0 ? l_残り[0] : l_候補[l_候補.Count / 10];
        }

        /// <summary>
        /// 種のリードのうち、ほかのリードが通して読んでいる最も長い区間 (キメラの継ぎ目やアダプターを外す)
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_番号">種のリードの番号</param>
        /// <param name="p_長さの下限">返す区間の長さの下限</param>
        /// <returns>区間の配列、短すぎれば null</returns>
        private static byte[]? Get_支持される区間(LongReadSet p_集まり, int p_番号, int p_長さの下限)
        {
            const int C_内側 = 100;
            var l_種 = p_集まり.A_リード群[p_番号];
            var l_差分 = new int[l_種.Length + 1];
            foreach (var l_一覧 in p_集まり.Get_当たり群(l_種))
            {
                foreach (var l_当たり in l_一覧)
                {
                    if (l_当たり.A_リード == p_番号 || l_当たり.A_対象終了 - l_当たり.A_対象開始 <= 2 * C_内側)
                    {
                        continue;
                    }

                    l_差分[l_当たり.A_対象開始 + C_内側]++;
                    l_差分[l_当たり.A_対象終了 - C_内側]--;
                }
            }

            var l_深さ = 0;
            var l_始まり = -1;
            var (l_最長の始まり, l_最長の長さ) = (0, 0);
            for (var l_位置 = 0; l_位置 <= l_種.Length; l_位置++)
            {
                l_深さ += l_差分[l_位置];
                if (l_深さ >= C_通しの下限 + 1 && l_位置 < l_種.Length)
                {
                    l_始まり = l_始まり < 0 ? l_位置 : l_始まり;
                }
                else if (l_始まり >= 0)
                {
                    if (l_位置 - l_始まり > l_最長の長さ)
                    {
                        (l_最長の始まり, l_最長の長さ) = (l_始まり, l_位置 - l_始まり);
                    }

                    l_始まり = -1;
                }
            }

            if (l_最長の長さ + (2 * C_内側) < p_長さの下限)
            {
                return null;
            }

            var l_から = Math.Max(0, l_最長の始まり - C_内側);
            var l_まで = Math.Min(l_種.Length, l_最長の始まり + l_最長の長さ + C_内側);
            return l_種[l_から..l_まで];
        }

        /// <summary>
        /// 環なら継ぎ目を跨ぐために先頭を末尾に足した配列
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_Is環">環か</param>
        /// <returns>当てる対象の配列</returns>
        internal static byte[] Get_当てる対象(byte[] p_配列, bool p_Is環)
        {
            return p_Is環 ? [.. p_配列, .. p_配列.AsSpan(0, Math.Min(p_配列.Length, C_環の足し))] : p_配列;
        }

        /// <summary>
        /// リードの当たりのうち、リードの上で互いに半分より重ならないものを得点の順に取る (反復などで重ねて当たるものを除く)
        /// </summary>
        /// <param name="p_当たり群">得点の高い順の当たり</param>
        /// <returns>主な当たり</returns>
        internal static List<ReadMapping> Get_主な当たり(List<ReadMapping> p_当たり群)
        {
            List<ReadMapping> l_結果 = [];
            foreach (var l_当たり in p_当たり群)
            {
                if (Is重ならない(l_当たり, l_結果))
                {
                    l_結果.Add(l_当たり);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 当たりが、取った当たりのどれともリードの上で半分より重ならないか
        /// </summary>
        /// <param name="p_当たり">当たり</param>
        /// <param name="p_取った">取った当たり</param>
        /// <returns>重ならなければ真</returns>
        internal static bool Is重ならない(ReadMapping p_当たり, List<ReadMapping> p_取った)
        {
            var (l_から, l_まで) = Get_元の向きの区間(p_当たり);
            return p_取った.All(x =>
            {
                var (l_他から, l_他まで) = Get_元の向きの区間(x);
                return Math.Min(l_まで, l_他まで) - Math.Max(l_から, l_他から) < (l_まで - l_から) / 2;
            });
        }

        /// <summary>
        /// 当たりがリードのどこを使うか (リードの元の向き)
        /// </summary>
        /// <param name="p_当たり">当たり</param>
        /// <returns>区間</returns>
        private static (int A_から, int A_まで) Get_元の向きの区間(ReadMapping p_当たり)
        {
            return p_当たり.A_Is逆 ? (p_当たり.A_リード長 - p_当たり.A_リード終了, p_当たり.A_リード長 - p_当たり.A_リード開始) : (p_当たり.A_リード開始, p_当たり.A_リード終了);
        }

        /// <summary>
        /// 別々の分子がくっついた継ぎ目で切ってから、通して読んだリードのない所で切る
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">延ばした配列</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_長さの下限">切る対象にする配列の長さの下限</param>
        /// <param name="p_継ぎ目群">見つけた継ぎ目の前後の配列を足す先</param>
        /// <returns>断片と、環か</returns>
        private static List<(byte[] A_配列, bool A_Is環)> Get_切り分けた断片(LongReadSet p_集まり, byte[] p_配列, bool p_Is環, int p_長さの下限, List<byte[]>? p_継ぎ目群)
        {
            if (p_配列.Length < p_長さの下限)
            {
                return Get_通して読める断片(p_集まり, p_配列, p_Is環, p_長さの下限);
            }

            // 1 か所だけでは、末端の繰り返しの向きが違う分子が混ざる所などと区別しにくい。
            // 通して読んだリードがほとんどない所のほかは、多くの継ぎ目に共通の配列が付いていると分かった後の組み直しでだけ切る
            var (l_断片群, l_継ぎ目群) = ChimericJunctionCutter.Get_切った断片群(p_集まり, p_配列, p_Is環, !p_集まり.A_Is継ぎ目で切る, p_集まり.A_Is継ぎ目で切る);
            p_継ぎ目群?.AddRange(l_継ぎ目群);
            if (l_断片群 is null)
            {
                return Get_通して読める断片(p_集まり, p_配列, p_Is環, p_長さの下限);
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 別々の分子がくっついたとみられる継ぎ目で切った ({p_配列.Length:N0} → {string.Join("、", l_断片群.Select(static x => x.Length.ToString("N0", CultureInfo.InvariantCulture)))} bp)"));
            return [.. l_断片群.SelectMany(x => Get_通して読める断片(p_集まり, x, false, p_長さの下限))];
        }

        /// <summary>
        /// 通して読んだリードのない所で切る
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">延ばした配列</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_長さの下限">切る対象にする配列の長さの下限</param>
        /// <returns>断片と、環か</returns>
        private static List<(byte[] A_配列, bool A_Is環)> Get_通して読める断片(LongReadSet p_集まり, byte[] p_配列, bool p_Is環, int p_長さの下限)
        {
            if (p_配列.Length < p_長さの下限)
            {
                return [(p_配列, p_Is環)];
            }

            var l_対象 = Get_当てる対象(p_配列, p_Is環);
            var l_差分 = new int[l_対象.Length + 1];
            foreach (var l_一覧 in p_集まり.Get_当たり群(l_対象))
            {
                foreach (var l_当たり in l_一覧)
                {
                    var l_から = l_当たり.A_対象開始 + C_通しの余白;
                    var l_まで = l_当たり.A_対象終了 - C_通しの余白;
                    if (l_から < l_まで)
                    {
                        l_差分[l_から]++;
                        l_差分[l_まで]--;
                    }
                }
            }

            var l_通し = new int[l_対象.Length];
            var l_深さ = 0;
            for (var l_位置 = 0; l_位置 < l_対象.Length; l_位置++)
            {
                l_深さ += l_差分[l_位置];
                l_通し[l_位置] = l_深さ;
            }

            if (p_Is環)
            {
                // 環の位置は、足した側と合わせて数える (先頭の近くは足した側で通る)
                var l_周長 = p_配列.Length;
                List<int> l_切れ目 = [];
                for (var l_位置 = 0; l_位置 < l_周長; l_位置++)
                {
                    if (l_通し[l_位置] + (l_位置 + l_周長 < l_対象.Length ? l_通し[l_位置 + l_周長] : 0) < C_通しの下限)
                    {
                        l_切れ目.Add(l_位置);
                    }
                }

                if (l_切れ目.Count == 0)
                {
                    return [(p_配列, true)];
                }

                var l_中 = l_切れ目[0];
                return Get_通して読める断片(p_集まり, [.. p_配列.AsSpan(l_中), .. p_配列.AsSpan(0, l_中)], false, p_長さの下限);
            }

            List<(byte[] A_配列, bool A_Is環)> l_結果 = [];
            var l_始まり = 0;
            for (var l_位置 = C_通しの余白 + 100; l_位置 < p_配列.Length - C_通しの余白 - 100; l_位置++)
            {
                if (l_通し[l_位置] >= C_通しの下限)
                {
                    continue;
                }

                l_結果.Add((p_配列[l_始まり..l_位置], false));
                while (l_位置 < p_配列.Length - 1 && l_通し[l_位置] < C_通しの下限)
                {
                    l_位置++;
                }

                l_始まり = l_位置;
            }

            l_結果.Add((p_配列[l_始まり..], false));
            return l_結果;
        }

        /// <summary>
        /// 混入を疑わない配列がどれも、組み直した配列に含まれるか
        /// </summary>
        /// <remarks>
        /// 本体 (先頭) 以外の配列で、そのリードの半分より多くが外す少ない株のリードのものは、無くなってよい (呼んだ側がそのまま書き出す)。
        /// 2 つの株で並びの違う所は少ない株だけの短い配列になることがあり、これが組めないからと分けるのをやめると本体が切れたままになる。
        /// </remarks>
        /// <param name="p_集まり">組み直す前の配列を作ったリード</param>
        /// <param name="p_前">組み直す前の配列</param>
        /// <param name="p_後">組み直した配列</param>
        /// <param name="p_外すリード">外す少ない株のリードの、p_集まり の中の番号</param>
        /// <param name="p_無くなる配列群">組み直した配列に含まれない、少ない株の配列</param>
        /// <returns>少ない株の配列のほかは、どれも半分以上が含まれれば真</returns>
        internal static bool Is配列が残る(LongReadSet p_集まり, List<形を決めた配列> p_前, List<形を決めた配列> p_後, HashSet<int> p_外すリード, out List<形を決めた配列> p_無くなる配列群)
        {
            p_無くなる配列群 = [];
            var l_後 = p_後.Select(static x => (x, 0D)).ToList();
            List<ReadMapping>[]? l_当たり群 = null;
            for (var l_番号 = 0; l_番号 < p_前.Count; l_番号++)
            {
                if (p_前[l_番号].A_混入 is { A_Is混入の疑い: true } || Is既出(LongSequence.Get_符号列(p_前[l_番号].A_配列), l_後, C_残るとみなす割合))
                {
                    continue;
                }

                if (l_番号 == 0)
                {
                    return false;
                }

                l_当たり群 ??= Get_割り当てた当たり群(p_集まり, p_前).A_当たり群;
                var l_リード = l_当たり群[l_番号].Select(static x => x.A_リード).Distinct().ToList();
                if (2 * l_リード.Count(p_外すリード.Contains) <= l_リード.Count)
                {
                    return false;
                }

                p_無くなる配列群.Add(p_前[l_番号]);
            }

            return true;
        }

        /// <summary>
        /// 既に作った配列にほぼ含まれるか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_結果">既に作った配列</param>
        /// <param name="p_割合">含まれるとみなす、揃う部分の割合</param>
        /// <returns>割合以上が揃えば真</returns>
        private static bool Is既出(byte[] p_配列, List<(形を決めた配列 A_配列, double A_深さ)> p_結果, double p_割合 = 0.8D)
        {
            var l_目印 = Minimizer.Get_目印群(p_配列);
            return p_結果.Any(x =>
            {
                var l_索引 = new MinimizerIndex(LongSequence.Get_符号列(x.A_配列.A_配列));
                var l_当たり = l_索引.Get_当たり群(0, l_目印, p_配列.Length);
                return Get_主な当たり(l_当たり).Sum(static y => y.A_リード終了 - y.A_リード開始) >= p_割合 * p_配列.Length;
            });
        }

        /// <summary>
        /// 配列に半分以上が当たるリードを説明済みにする
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_説明済み">説明済みの印</param>
        internal static void V_説明済みにする(LongReadSet p_集まり, byte[] p_配列, bool p_Is環, bool[] p_説明済み)
        {
            var l_当たり群 = p_集まり.Get_当たり群(Get_当てる対象(p_配列, p_Is環));
            for (var l_番 = 0; l_番 < l_当たり群.Length; l_番++)
            {
                if (Get_主な当たり(l_当たり群[l_番]).Sum(static x => x.A_リード終了 - x.A_リード開始) >= p_集まり.A_リード群[l_番].Length / 2)
                {
                    p_説明済み[l_番] = true;
                }
            }
        }

        /// <summary>
        /// 当たりを塩基の単位で並べる (深さが上限を超えるなら、リードの番号で等間隔に間引く)
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_対象">対象の配列</param>
        /// <param name="p_当たり群">当たり</param>
        /// <returns>向きを揃えたリードと並び</returns>
        private static List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> Get_並び群(LongReadSet p_集まり, byte[] p_対象, List<ReadMapping> p_当たり群)
        {
            var l_深さ = p_当たり群.Sum(static x => (long)(x.A_対象終了 - x.A_対象開始)) / (double)Math.Max(1, p_対象.Length);
            var l_残す割合 = Math.Min(1D, C_磨きの深さ / Math.Max(1D, l_深さ));
            var l_選んだ = p_当たり群.Where((_, x) => Math.Floor((x + 1) * l_残す割合) > Math.Floor(x * l_残す割合)).ToList();
            var l_結果 = new (byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)[l_選んだ.Count];
            _ = Parallel.For(0, l_選んだ.Count, l_番 =>
            {
                var l_リード = p_集まり.Get_向きを揃えたリード(l_選んだ[l_番]);
                l_結果[l_番] = (l_リード, ReadAligner.Get_整列(p_対象, l_リード, l_選んだ[l_番]), l_選んだ[l_番].A_Is逆);
            });
            return [.. l_結果];
        }

        /// <summary>
        /// リードの多数決で繰り返し磨く (環は回して、継ぎ目も内側にして磨く)
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">磨く前の配列</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_Is端を足す">線状の端を、届いたリードのはみ出しで伸ばすか</param>
        /// <returns>磨いた配列</returns>
        private static byte[] Get_磨いた配列(LongReadSet p_集まり, byte[] p_配列, bool p_Is環, bool p_Is端を足す = true)
        {
            // 延長はリードのはみ出しが短いと止まるので、線状の端は届いたリードの中央のはみ出しだけ足してから磨く
            var l_配列 = p_Is環 || !p_Is端を足す ? p_配列 : LongSequence.Get_逆相補(Get_右端を足した配列(p_集まり, LongSequence.Get_逆相補(Get_右端を足した配列(p_集まり, p_配列))));
            for (var l_回 = 0; l_回 < C_磨きの回数; l_回++)
            {
                if (p_Is環)
                {
                    var l_中 = l_配列.Length / 2;
                    l_配列 = [.. l_配列.AsSpan(l_中), .. l_配列.AsSpan(0, l_中)];
                }

                var l_当たり群 = p_集まり.Get_当たり群(l_配列).SelectMany(Get_主な当たり).ToList();
                var (l_次, l_置き換えた数) = ConsensusPolisher.Get_磨いた配列(l_配列, Get_並び群(p_集まり, l_配列, l_当たり群));
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 磨き {l_回 + 1} 回目: {l_置き換えた数:N0} 区間を置き換えた ({l_配列.Length:N0} → {l_次.Length:N0} bp)"));
                l_配列 = l_次;
                if (l_置き換えた数 == 0 && !p_Is環)
                {
                    break;
                }
            }

            // 最後に、同じ塩基の長い連続の長さを鎖ごとに数え直す
            var l_当たり = p_集まり.Get_当たり群(l_配列).SelectMany(Get_主な当たり).ToList();
            var (l_直した, l_直した数) = ConsensusPolisher.Get_連続を直した配列(l_配列, Get_並び群(p_集まり, l_配列, l_当たり));
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 同じ塩基の連続の長さを {l_直した数:N0} か所直した"));
            return l_直した;
        }

        /// <summary>
        /// リードを並べ直して、両鎖の割れた塩基と欠けた塩基を直す (環は先頭を末尾に足して、継ぎ目も内側にする)
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">組み上げた配列</param>
        /// <returns>直した配列 (末端反復があれば長さを数え直す)</returns>
        private static 形を決めた配列 Get_塩基を直した配列(LongReadSet p_集まり, 形を決めた配列 p_配列)
        {
            var l_元 = LongSequence.Get_符号列(p_配列.A_配列);
            var l_長さ = l_元.Length;
            var l_対象 = Get_当てる対象(l_元, p_配列.A_形 == 配列の形.環状);
            var l_当たり = p_集まり.Get_当たり群(l_対象).SelectMany(Get_主な当たり).ToList();
            var l_並び群 = Get_並び群(p_集まり, l_対象, l_当たり);
            var (l_直した, l_数) = ConsensusPolisher.Get_鎖で割れた塩基を直した配列(l_対象, l_並び群);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 鎖で割れた塩基を {l_数:N0} か所直した"));

            // 環は、継ぎ目を跨ぐリードが並ぶよう、足した側の半分までを先頭の近くの代わりに調べる
            var l_半分 = (l_対象.Length - l_長さ) / 2;
            var l_欠け = ConsensusPolisher.Get_欠けた塩基(l_直した, l_並び群, l_半分, l_長さ + l_半分);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 欠けた塩基を {l_欠け.Count:N0} か所に足した"));

            // 環の先頭の近くは、継ぎ目を跨ぐリードが並ぶ足した側の塩基を使う
            l_直した.AsSpan(l_長さ, l_半分).CopyTo(l_直した);
            List<byte> l_結果 = new(l_長さ + 1024);
            var l_次 = 0;
            foreach (var (l_位置, l_塩基) in l_欠け.Select(x => (A_位置: x.A_位置 % l_長さ, x.A_塩基)).OrderBy(static x => x.A_位置))
            {
                l_結果.AddRange(l_直した.AsSpan(l_次, l_位置 + 1 - l_次));
                l_結果.AddRange(l_塩基);
                l_次 = l_位置 + 1;
            }

            l_結果.AddRange(l_直した.AsSpan(l_次, l_長さ - l_次));
            var l_文字列 = LongSequence.Get_文字列([.. l_結果]);
            return p_配列.A_形 == 配列の形.末端反復 && Get_両端の反復長(l_文字列) is > 0 and var l_反復長
                ? p_配列 with { A_配列 = l_文字列, A_末端反復長 = l_反復長 }
                : p_配列 with { A_配列 = l_文字列 };
        }

        /// <summary>
        /// 右の端に届くリードのはみ出しの中央値が正なら、その長さのはみ出しを持つリードの塩基を足す
        /// </summary>
        /// <remarks>
        /// 分子の端では大半のリードがそこで終わるので中央値は 0 前後になり、端が手前で切れているときだけ伸びる。
        /// </remarks>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">配列</param>
        /// <returns>足した配列</returns>
        private static byte[] Get_右端を足した配列(LongReadSet p_集まり, byte[] p_配列)
        {
            const int C_届くとみなす余り = 300;
            const int C_足す上限 = 500;
            var l_ずれ = Math.Max(0, p_配列.Length - (4 * C_届くとみなす余り));
            var l_末尾 = p_配列[l_ずれ..];
            List<(int A_はみ出し, ReadMapping A_当たり, int A_対象, int A_リード)> l_届く = [];
            foreach (var l_一覧 in p_集まり.Get_当たり群(l_末尾))
            {
                if (l_一覧.Count == 0 || l_一覧[0].A_対象終了 < l_末尾.Length - C_届くとみなす余り)
                {
                    continue;
                }

                var l_当たり = l_一覧[0];
                var (l_t, l_r) = ReadAligner.Get_右端(l_末尾, p_集まり.Get_向きを揃えたリード(l_当たり), l_当たり.A_対象終了, l_当たり.A_リード終了);
                l_届く.Add((l_当たり.A_リード長 - l_r - (l_末尾.Length - l_t), l_当たり, l_t, l_r));
            }

            if (l_届く.Count < C_通しの下限 + 1)
            {
                return p_配列;
            }

            var l_中央 = l_届く.OrderBy(static x => x.A_はみ出し).ThenBy(static x => x.A_当たり.A_リード).ElementAt(l_届く.Count / 2);
            if (l_中央.A_はみ出し is <= 0 or > C_足す上限)
            {
                return p_配列;
            }

            var l_リード = p_集まり.Get_向きを揃えたリード(l_中央.A_当たり);
            return [.. p_配列.AsSpan(0, l_ずれ + l_中央.A_対象), .. l_リード.AsSpan(l_中央.A_リード)];
        }

        /// <summary>
        /// 分子の端の積み上がりで形を決め、端を揃える
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">磨いた配列</param>
        /// <param name="p_Is環">環に閉じたか</param>
        /// <returns>形を決めた配列と、平均の深さ</returns>
        private static (形を決めた配列 A_配列, double A_深さ) Get_形を決めた配列(LongReadSet p_集まり, byte[] p_配列, bool p_Is環)
        {
            var l_長さ = p_配列.Length;
            var l_対象 = Get_当てる対象(p_配列, p_Is環);
            var l_順鎖 = new long[l_長さ];
            var l_逆鎖 = new long[l_長さ];
            var l_深さ = new int[l_長さ];
            var l_塩基の合計 = 0L;
            var l_当たり群 = p_集まり.Get_当たり群(l_対象);
            foreach (var l_一覧 in l_当たり群)
            {
                foreach (var l_当たり in Get_主な当たり(l_一覧))
                {
                    l_塩基の合計 += l_当たり.A_対象終了 - l_当たり.A_対象開始;
                    for (var l_位置 = l_当たり.A_対象開始; l_位置 < l_当たり.A_対象終了 && (p_Is環 || l_位置 < l_長さ); l_位置++)
                    {
                        l_深さ[l_位置 % l_長さ]++;
                    }

                    // リードの元の 5' 端は、順向きなら当たりの左端、逆向きなら右端
                    var l_リード = p_集まり.Get_向きを揃えたリード(l_当たり);
                    if (!l_当たり.A_Is逆)
                    {
                        var (l_t, l_r) = ReadAligner.Get_左端(l_対象, l_リード, l_当たり);
                        if (l_r <= C_端の余りの上限 && (p_Is環 || l_t - l_r >= -C_端の余りの上限))
                        {
                            l_順鎖[Get_位置(l_t - l_r, l_長さ, p_Is環)]++;
                        }
                    }
                    else
                    {
                        var (l_t, l_r) = ReadAligner.Get_右端(l_対象, l_リード, l_当たり.A_対象終了, l_当たり.A_リード終了);
                        var l_余り = l_リード.Length - l_r;
                        if (l_余り <= C_端の余りの上限)
                        {
                            l_逆鎖[Get_位置(l_t + l_余り - 1, l_長さ, p_Is環)]++;
                        }
                    }
                }
            }

            var l_平均の深さ = (double)l_塩基の合計 / l_長さ;
            var l_文字列 = LongSequence.Get_文字列(p_配列);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 端の候補: 順鎖 {Get_内訳(l_順鎖)}、逆鎖 {Get_内訳(l_逆鎖)}"));
            if (p_Is環)
            {
                return (LongReadTopology.Get_形を決めた環(l_文字列, l_順鎖, l_逆鎖, l_深さ), l_平均の深さ);
            }

            return (Get_形を決めた線(l_文字列, l_順鎖, l_逆鎖), l_平均の深さ);
        }

        /// <summary>
        /// 環に閉じなかった配列を、両端の積み上がりで切りそろえ、末端反復があれば書く
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_順鎖">順鎖の 5' 端の数</param>
        /// <param name="p_逆鎖">逆鎖の 5' 端の数</param>
        /// <returns>形を決めた配列</returns>
        private static 形を決めた配列 Get_形を決めた線(string p_配列, long[] p_順鎖, long[] p_逆鎖)
        {
            const int C_端の近く = 5000;
            // 末端反復の写しに当たったリードが反対の端の近くに積み上がるので、左端は先頭の側、右端は末尾の側だけで探す
            var l_幅 = Math.Min(C_端の近く, p_配列.Length / 2);
            var l_左端 = LongReadTopology.Get_端の位置(p_順鎖[..l_幅], p_Is環: false, (double)p_順鎖.Sum() / p_順鎖.Length);
            var l_右端 = LongReadTopology.Get_端の位置(p_逆鎖[^l_幅..], p_Is環: false, (double)p_逆鎖.Sum() / p_逆鎖.Length) is { } l_番 ? p_配列.Length - l_幅 + l_番 : (int?)null;
            var l_から = l_左端 ?? 0;
            var l_まで = l_右端 is { } l_c ? l_c + 1 : p_配列.Length;
            var l_Is両端 = l_左端 is not null && l_右端 is not null;
            var l_配列 = p_配列[l_から..l_まで];
            var l_反復長 = Get_両端の反復長(l_配列);
            if (l_Is両端 && l_反復長 > 0)
            {
                return new 形を決めた配列(l_配列, 配列の形.末端反復, l_反復長);
            }

            return new 形を決めた配列(l_配列, l_Is両端 ? 配列の形.線状 : 配列の形.断片);
        }

        /// <summary>
        /// 先頭と末尾に同じ配列があれば、その長さ (末端反復)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>長さ、なければ 0</returns>
        public static int Get_両端の反復長(string p_配列)
        {
            const int C_端の余り = 100;
            const int C_反復の上限 = 40000;
            var l_幅 = Math.Min(C_反復の上限, p_配列.Length / 2);
            var l_頭 = LongSequence.Get_符号列(p_配列[..l_幅]);
            var l_尾 = LongSequence.Get_符号列(p_配列[^l_幅..]);
            var l_当たり = new MinimizerIndex(l_頭).Get_当たり群(0, Minimizer.Get_目印群(l_尾), l_尾.Length)
                .FirstOrDefault(x => !x.A_Is逆 && x.A_対象開始 <= C_端の余り && x.A_リード終了 >= l_幅 - C_端の余り);
            return l_当たり is null ? 0 : l_幅 - l_当たり.A_リード位置群[0] + l_当たり.A_対象位置群[0];
        }

        /// <summary>
        /// 対象の位置を配列の上の位置にする
        /// </summary>
        /// <param name="p_位置">対象の位置</param>
        /// <param name="p_長さ">配列の長さ</param>
        /// <param name="p_Is環">環か</param>
        /// <returns>位置</returns>
        private static int Get_位置(int p_位置, int p_長さ, bool p_Is環)
        {
            return p_Is環 ? ((p_位置 % p_長さ) + p_長さ) % p_長さ : Math.Clamp(p_位置, 0, p_長さ - 1);
        }

        /// <summary>
        /// ログに書く、数の多い位置の内訳
        /// </summary>
        /// <param name="p_数">位置ごとの数</param>
        /// <returns>内訳</returns>
        private static string Get_内訳(long[] p_数)
        {
            var l_上位 = Enumerable.Range(0, p_数.Length).OrderByDescending(x => p_数[x]).Take(3).Select(x => FormattableString.Invariant($"{x}:{p_数[x]}"));
            return FormattableString.Invariant($"合計 {p_数.Sum()} 本、上位 {string.Join(", ", l_上位)}");
        }

        #endregion
    }
}
