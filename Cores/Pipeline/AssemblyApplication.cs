using System.Text;
using Tsugiki.Commons;
using Tsugiki.Cores.LongRead;
using Tsugiki.Cores.Preprocessing;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.Pipeline
{
    /// <summary>
    /// コマンドラインの実行とパイプラインを調停する
    /// </summary>
    internal static class AssemblyApplication
    {
        #region 定数

        /// <summary>
        /// 項目 Unhandled Tsugiki s method
        /// </summary>
        private const string C_項目_Unhandled_Tsugiki_s_method = "Unhandled Tsugiki's method";

        /// <summary>
        /// 項目区切り
        /// </summary>
        private const string C_項目区切り = ", ";

        /// <summary>
        /// 入力配置の制約メッセージ
        /// </summary>
        private const string C_入力配置の制約メッセージ = "Input reads must be outside the output directory";

        /// <summary>
        /// 通した少数側の割合の合計がこれを超えた配列に、株が混ざっているかもしれない印 (mixture=possible) を付ける
        /// </summary>
        public const double C_混ざりの恐れの割合の合計 = 0.5D;

        /// <summary>
        /// 一時ディレクトリの中で塩基列の控えを置くディレクトリ名
        /// </summary>
        private const string C_塩基列控えの置き場所名 = "bases";

        /// <summary>
        /// k-mer を数える作業ディレクトリ名
        /// </summary>
        private const string C_kmer作業ディレクトリ名 = "kmer";

        /// <summary>
        /// 間引いたリードを置くディレクトリ名
        /// </summary>
        private const string C_間引いたリードの置き場所名 = "thinned";

        /// <summary>
        /// 間引いたリードの k-mer を数える作業ディレクトリ名
        /// </summary>
        private const string C_間引いた後のkmer作業ディレクトリ名 = "kmer_thinned";

        /// <summary>
        /// 短いリードの少数派を小さい k で拾い直すときの k-mer カウンタの置き場の名前
        /// </summary>
        private const string C_短いリードの拾い直しのkmer作業ディレクトリ名 = "kmer_short_rescue";

        /// <summary>
        /// 出力に乗らなかったリードを組むときの k-mer カウンタの置き場の名前
        /// </summary>
        private const string C_残りのkmer作業ディレクトリ名 = "kmer_leftover";

        /// <summary>
        /// 小さい k から順に組むときの置き場の名前
        /// </summary>
        private const string C_小さいkの作業ディレクトリ名 = "kmer_ladder";

        /// <summary>
        /// k を上げて組み直すときの置き場の名前
        /// </summary>
        private const string C_上げたkの作業ディレクトリ名 = "kmer_raised";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// エントリポイント
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>成功なら 0、失敗なら 1</returns>
        public static int Get_終了コード(string[] p_引数列)
        {
            var l_元設定 = ConfigurationManager.A_実行時引数;
            try
            {
                V_実行(p_引数列);
                return 0;
            }
            catch (開始できない例外 l_例外)
            {
                Logger.V_出力_標準エラー(メッセージID.開始できない, l_例外.Message);
                return 1;
            }
            catch (Exception l_例外)
            {
                Logger.V_出力_エラー(C_項目_Unhandled_Tsugiki_s_method, l_例外);
                if (Isメモリ不足(l_例外) && ConfigurationManager.A_実行時引数.A_メモリ上限 is { } l_上限)
                {
                    Logger.V_出力(メッセージID.メモリ上限で足りなかった, l_上限);
                }

                return 1;
            }
            finally
            {
                塩基列控え.V_全消去();
                塩基列控え.A_置き場所 = null;
                Logger.V_終了_ファイル出力();
                ConfigurationManager.A_実行時引数 = l_元設定;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 例外がメモリ不足か (並列処理の中で起きて AggregateException に包まれたものも含む)
        /// </summary>
        /// <param name="p_例外">例外</param>
        /// <returns>メモリ不足なら真</returns>
        private static bool Isメモリ不足(Exception p_例外)
        {
            return p_例外 is OutOfMemoryException || (p_例外 is AggregateException l_束 && l_束.Flatten().InnerExceptions.Any(static x => x is OutOfMemoryException));
        }

        /// <summary>
        /// 引数を解釈する (誤りは、理由だけを出して止まる例外にする)
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>実行時引数</returns>
        private static Parameters Get_実行時引数(string[] p_引数列)
        {
            try
            {
                return ArgumentsReader.Get_実行時引数(p_引数列);
            }
            catch (ArgumentException l_例外)
            {
                throw new 開始できない例外(l_例外.Message);
            }
        }

        /// <summary>
        /// 引数を解釈して、リードの下調べから unitig の書き出しまでを走らせる
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        private static void V_実行(string[] p_引数列)
        {
            Console.OutputEncoding = Encoding.UTF8;
            if (p_引数列.Length == 0)
            {
                Console.WriteLine(HelpText.Get_概要());
                return;
            }

            var l_引数 = Get_実行時引数(p_引数列);
            ConfigurationManager.A_実行時引数 = l_引数;
            Messages.A_言語 = l_引数.A_言語;
            Logger.A_水準 = l_引数.A_ログ水準;
            中間データ置き場.A_Is有効 = l_引数.A_Isオンメモリ;
            塩基列控え.A_置き場所 = Path.Combine(l_引数.A_一時ディレクトリ, C_塩基列控えの置き場所名);
            if (l_引数.A_Isバージョンモード)
            {
                Console.WriteLine(HelpText.Get_概要());
                return;
            }

            if (l_引数.A_Isヘルプモード)
            {
                Console.WriteLine(HelpText.Get_ヘルプ());
                return;
            }

            if (l_引数.A_メモリ上限バイト数 is { } l_上限)
            {
                Logger.V_出力(Util.Is成功_適用_ヒープ上限(l_上限) ? メッセージID.メモリ上限を掛けた : メッセージID.メモリ上限を掛けられなかった, l_引数.A_メモリ上限!);
            }

            if (中間データ置き場.A_Is有効)
            {
                foreach (var l_パス in l_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }).Where(x => !string.IsNullOrWhiteSpace(x)).Distinct())
                {
                    中間データ置き場.V_取り込み(l_パス);
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 入力リードをメモリに読み込んだ (圧縮後 {中間データ置き場.A_使用量 / 1048576D:F0} MB)"));
            }

            for (var l_引 = 0; l_引 < l_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = l_引数.A_ライブラリ群[l_引];
                PhredSniffer.V_解決_Phredオフセット(l_引数, l_引, l_順リード, l_逆リード);
            }

            var l_一時ディレクトリ = V_作成_一時ディレクトリ(l_引数);
            if (l_引数.A_長リードのパス.Length > 0)
            {
                // 長いリードは de Bruijn グラフとは別の経路で組み立てる
                Logger.V_出力_設定(l_引数);
                Logger.V_出力_タイムスタンプ();
                Logger.V_出力(メッセージID.Unitig構築開始);
                LongReadAssembler.V_組み立て(l_引数, l_一時ディレクトリ);
                if (l_引数.A_Is一時ディレクトリ削除)
                {
                    V_削除_中間ファイル(l_一時ディレクトリ);
                }

                Logger.V_出力_タイムスタンプ();
                return;
            }

            // 末尾の G が残っていると、アダプターの頭が末端に見えないので、先に削る
            PolyGTrimmer.V_削る(l_引数, l_一時ディレクトリ);
            // アダプターを切ったら、リード長と k も切ったリードで決める (切らないライブラリはファイルが同じなので、結果も同じ)
            AdapterTrimmer.V_切る(l_引数, l_一時ディレクトリ);
            var l_リード長 = ReadLengthSniffer.Get_梯子上限のリード長(l_引数.A_ライブラリ群, out var l_リード長分布);
            l_引数.Set_ライブラリのリード長(l_引数.A_ライブラリ群.Select(x => ReadLengthSniffer.Get_代表リード長(x.A_順リード, x.A_逆リード) ?? l_リード長 ?? 0));
            if (l_リード長 is { } l_観測リード長)
            {
                Logger.V_出力(メッセージID.リード長の観測値, l_観測リード長);
            }

            if (l_リード長分布.Count > 1)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] リード長の分布: {string.Join(C_項目区切り, l_リード長分布.OrderByDescending(x => x.Key).Select(x => $"{x.Key}bp x {x.Value:N0}"))}"));
            }

            KmerLengthSelector.V_解決_k長(l_引数, l_リード長);
            // タイル状のアンプリコンなら、短く重なる対を 1 本に繋ぐ (k は元のリード長で決めたあと)
            l_引数.A_Isアンプリコン = l_引数.A_アンプリコン扱い == アンプリコン扱い.常に
                || (l_引数.A_アンプリコン扱い == アンプリコン扱い.自動 && AmpliconSniffer.Isアンプリコン(l_引数.A_ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード })));
            if (l_引数.A_Isアンプリコン)
            {
                PairMerger.V_繋ぐ(l_引数, l_一時ディレクトリ);
            }

            Logger.V_出力_設定(l_引数);
            Logger.V_出力_タイムスタンプ();
            V_書き出し_unitig(l_引数, l_一時ディレクトリ, l_リード長);
            if (l_引数.A_Is一時ディレクトリ削除)
            {
                V_削除_中間ファイル(l_一時ディレクトリ);
            }

            Logger.V_出力_タイムスタンプ();
        }

        /// <summary>
        /// 一時ディレクトリ (出力先) を作り、ログのファイルへの書き出しを始める (入力が中にある・既にあるなら止める)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <returns>一時ディレクトリのパス</returns>
        private static string V_作成_一時ディレクトリ(Parameters p_引数)
        {
            var l_一時ディレクトリ = Path.Combine(Environment.CurrentDirectory, p_引数.A_一時ディレクトリ);
            var l_絶対作業パス = Path.GetFullPath(l_一時ディレクトリ).TrimEnd(Path.DirectorySeparatorChar) + Path.DirectorySeparatorChar;
            foreach (var l_入力 in p_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }).Append(p_引数.A_長リードのパス))
            {
                if (!string.IsNullOrWhiteSpace(l_入力) && Path.GetFullPath(l_入力).StartsWith(l_絶対作業パス, StringComparison.OrdinalIgnoreCase))
                {
                    throw new 開始できない例外(C_入力配置の制約メッセージ);
                }
            }

            if (Path.Exists(l_一時ディレクトリ))
            {
                throw new 開始できない例外(Messages.Get_文言(メッセージID.一時ディレクトリが既にある, p_引数.A_一時ディレクトリ));
            }

            _ = Directory.CreateDirectory(l_一時ディレクトリ);
            Logger.V_開始_ファイル出力(l_一時ディレクトリ);
            return l_一時ディレクトリ;
        }

        /// <summary>
        /// k-mer を数えてカットオフを決め、unitig を組み上げ、環の形を決めて FASTA に書き出す
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ (出力先)</param>
        /// <param name="p_リード長">観測したリード長、分からなければ null</param>
        private static void V_書き出し_unitig(Parameters p_引数, string p_一時ディレクトリ, int? p_リード長)
        {
            // 組み上げの索引は形を決めたら手放してから、短いリードの拾い直しの索引を作る (2 つを同時に持たない)
            var (l_配列群, l_変異, l_組み上げのファイル群) = Get_形を決めた配列群と変異(p_引数, p_一時ディレクトリ, p_リード長);
            if (KmerLengthSelector.Is上げられる(p_引数, p_リード長))
            {
                // 株が何本も混ざって細切れなら、違いどうしが離れて見えるように k を上げて、初めから組み直す
                var (l_絡み, l_最長) = TangleDetector.Get_割合(l_配列群, p_引数.A_k長);
                if (TangleDetector.Is細切れ(l_絡み, l_最長))
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 株が何本も混ざって細切れになったので、k を {p_引数.A_k長} から {Consts.細切れのときのk長} に上げて組み直す (本体の塊の塩基のうち、分かれ道に挟まれた短い配列が {100D * l_絡み:F1}%、最長の配列が {100D * l_最長:F1}%)"));
                    using var l_計測 = new StageTimer($"raise k={Consts.細切れのときのk長}");
                    p_引数 = p_引数.Get_kを変えた写し(Consts.細切れのときのk長, 0UL);
                    var l_置き場 = Path.Combine(p_一時ディレクトリ, C_上げたkの作業ディレクトリ名);
                    _ = Directory.CreateDirectory(l_置き場);
                    (l_配列群, l_変異, l_組み上げのファイル群) = Get_形を決めた配列群と変異(p_引数, l_置き場, p_リード長);
                }
                else
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 本体の塊の塩基のうち、分かれ道に挟まれた短い配列は {100D * l_絡み:F1}%、最長の配列は {100D * l_最長:F1}% (k は上げない)"));
                }
            }

            l_変異 = [.. l_変異, .. Get_短いリードで拾い直した変異(p_引数, p_一時ディレクトリ, l_配列群, l_変異, l_組み上げのファイル群)];
            List<string> l_本体群 = [.. l_配列群.Select(static x => x.A_配列)];
            using (new StageTimer("attach minors"))
            {
                l_配列群 = Get_少数側を足した配列群(l_配列群, l_変異, p_引数.A_k長);
            }

            l_配列群 = [.. l_配列群, .. Get_残りから組んだ配列群(p_引数, p_一時ディレクトリ, l_配列群, l_本体群)];
            var l_残した配列群 = HomopolymerFilter.Get_残した配列群(l_配列群, p_引数.A_k長);
            if (l_残した配列群.Count < l_配列群.Count)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 1 種類の塩基だけでできた、どこにも繋がらない配列 {l_配列群.Count - l_残した配列群.Count} 本を書き出さない (読めなかったリードや poly(A) だけのリードなど)"));
                l_配列群 = l_残した配列群;
            }

            using (new StageTimer("junctions"))
            {
                l_配列群 = JunctionMarker.Get_印を付けた配列群(l_配列群);
            }

            var l_出力パス = ContigFileWriter.Get_書き出したパス(l_配列群, p_一時ディレクトリ);

            List<(string A_配列, int A_回数)> l_代表群;
            using (new StageTimer("representative"))
            {
                l_代表群 = RepresentativeAssembler.Get_代表群(l_配列群.Where(ContigFileWriter.Is本体).Select(static x => x.A_配列), () => FastqReader.Get_全ペア塩基列(p_引数.A_ライブラリ群), p_引数.A_k長);
                RepresentativeAssembler.V_書き出す(l_代表群, p_一時ディレクトリ);
            }

            using (new StageTimer("report"))
            {
                ResultReporter.V_出力_まとめ(l_配列群, l_出力パス, l_代表群.Count);
            }
        }

        /// <summary>
        /// 出力に乗らなかったリードだけを小さい k で組み、足す配列を返す (多数側を通す書き方で、タイル状のアンプリコンでないときだけ)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_配列群">少数側まで足した配列群</param>
        /// <param name="p_本体群">少数側を足す前の配列群</param>
        /// <returns>足す配列群</returns>
        private static List<形を決めた配列> Get_残りから組んだ配列群(Parameters p_引数, string p_一時ディレクトリ, List<形を決めた配列> p_配列群, List<string> p_本体群)
        {
            if (p_引数.A_変異の書き方 != 変異の書き方.通す || p_引数.A_Isアンプリコン)
            {
                return [];
            }

            using var l_計測 = new StageTimer($"leftover reads k={LeftoverAssembler.C_k長}");
            var l_結果 = LeftoverAssembler.Get_残りの組み立て([.. p_配列群.Select(static x => x.A_配列)], LeftoverAssembler.Get_対群(p_引数), Path.Combine(p_一時ディレクトリ, C_残りのkmer作業ディレクトリ名), Math.Max(1, p_引数.A_スレッド数));
            var l_始め = FormattableString.Invariant($"[Info] 出力の配列に乗らないリード {l_結果.A_残った数:N0} 本 (組) を k={LeftoverAssembler.C_k長} で別に組んだ: ");
            Logger.V_出力_そのまま(l_始め + (l_結果.A_見送った長さ > 0L
                ? FormattableString.Invariant($"{LeftoverAssembler.C_足す最短} bp 以上の配列が合わせて {l_結果.A_見送った長さ:N0} bp になり、出力の合計より長いので、宿主のゲノムなどが薄く混ざっているとみて足さない")
                : FormattableString.Invariant($"{LeftoverAssembler.C_足す最短} bp 以上の配列 {l_結果.A_足す配列群.Count} 本 (合わせて {l_結果.A_足す配列群.Sum(static x => (long)x.Length):N0} bp) を leftover=true の印で足した (浅い分節のほか、宿主や混入のこともある)")));
            return [.. Get_重なりで繋いだ残り(p_引数, l_結果.A_足す配列群, p_本体群).Select(static x => new 形を決めた配列(x, 配列の形.断片) { A_Is残りから組んだ = true })];
        }

        /// <summary>
        /// 残りのリードから組んだ配列どうしを、リード対と端の重なりで繋ぐ (本体とは繋がない)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_残り群">残りのリードから組んだ配列群 (長い順)</param>
        /// <param name="p_本体群">少数側を足す前の配列群 (対の相手を数えるためだけに使う)</param>
        /// <returns>繋いだ後の配列群 (長い順)</returns>
        private static List<string> Get_重なりで繋いだ残り(Parameters p_引数, List<string> p_残り群, List<string> p_本体群)
        {
            if (p_残り群.Count < 2 || !p_引数.A_Hasペア)
            {
                return p_残り群;
            }

            using var l_計測 = new StageTimer("leftover overlaps");
            var l_対のライブラリ群 = p_引数.A_ライブラリ群.Where(static x => !string.IsNullOrWhiteSpace(x.A_逆リード)).ToList();
            // 残りの配列はどれも数回の深さしかないので、深さは揃っているとみる。本体の短い断片は、残りの配列と同じ所の切れ端のことがあるので、残りを組む段と同じく無いものとする
            var l_本体 = p_本体群.ToHashSet(StringComparer.Ordinal);
            var l_結果 = PairOverlapJoiner.Get_繋いだ配列群([.. p_本体群.Where(static x => x.Length >= LeftoverAssembler.C_出力の最短), .. p_残り群], LeftoverAssembler.C_k長, () => [.. PairLinkJoiner.Get_頭の対群(FastqReader.Get_全ペア塩基列(l_対のライブラリ群))], () => FastqReader.Get_生リード列([.. KmerCounting.Get_ファイル群(p_引数).Select(static x => x.A_パス)]), static x => [.. x.Select(static _ => 1D)], Math.Max(1, p_引数.A_スレッド数), out var l_所, p_残り群.ToHashSet(StringComparer.Ordinal));
            return l_所.Count == 0 ? p_残り群 : [.. l_結果.Where(x => !l_本体.Contains(x)).OrderByDescending(static x => x.Length).ThenBy(static x => x, StringComparer.Ordinal)];
        }

        /// <summary>
        /// k-mer を数えてカットオフを決め、unitig を組み上げ、環の形を決める (少数側はまだ足さない)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ (出力先)</param>
        /// <param name="p_リード長">観測したリード長、分からなければ null</param>
        /// <param name="p_前の段の配列群">索引に k-mer を足す、前の段の小さい k で組んだ配列群 (なければ null)</param>
        /// <returns>形を決めた配列群、少数側の違い (泡と拾い直し)、組み上げに使ったリードのファイル (間引いたならそのファイル)</returns>
        private static (List<形を決めた配列> A_配列群, List<変異の泡> A_変異, List<(string A_パス, int A_Phredオフセット)> A_組み上げのファイル群) Get_形を決めた配列群と変異(Parameters p_引数, string p_一時ディレクトリ, int? p_リード長, List<string>? p_前の段の配列群 = null)
        {
            Logger.V_出力(メッセージID.kmerインデックス構築開始);
            using var l_kmerインデックス = Get_組み上げに使う索引(p_引数, p_一時ディレクトリ, p_リード長, p_前の段の配列群, out var l_組み上げのファイル群);
            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.kmerカットオフ適用);
            using (new StageTimer($"cutoff k={p_引数.A_k長}"))
            {
                // カットオフ未満でも 2 回以上出た k-mer は、少数側の道を拾い直すために泡を片付けるまで控えておく
                // (切る書き方では拾い直さない。本物の違いの泡はどれも切るので、薄い違いまで拾うと配列が細かく切れる)
                l_kmerインデックス.V_適用_カットオフ(p_引数.A_kmerカットオフ, p_引数.A_変異の書き方 == 変異の書き方.通す ? MinorPathRescuer.C_控えの下限 : 0UL);
            }

            // 小さい k の段は、次の k に k-mer を足すためだけに組むので、株の区別と浅い所の拾い上げ、繋ぎ、形の判定は省く
            var l_Is小さいkの段 = p_前の段の配列群 is not null;
            if (l_Is小さいkの段)
            {
                using var l_小片の計測 = new StageTimer("ladder fragments");
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] どこにも繋がらない {KmerLadder.C_残す最短} bp 未満の小片 {KmerLadder.V_除く_小片(l_kmerインデックス, p_引数.A_k長)} 本を除いた (残る k-mer {l_kmerインデックス.A_信頼kmer数:N0} 個)"));
                if (KmerLadder.Is多すぎる(l_kmerインデックス.A_信頼kmer数))
                {
                    return ([], [], l_組み上げのファイル群);
                }
            }

            KmerHistogram.V_出力_スペクトル(l_kmerインデックス.A_出現回数ヒストグラム, p_引数.A_k長, p_リード長);
            V_出力_少数派の下限(ReadNormalizer.Get_深さの見積り(l_kmerインデックス.A_出現回数ヒストグラム), p_引数.A_kmerカットオフ, p_引数.A_変異の書き方 == 変異の書き方.通す);
            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.Unitig構築開始);
            // 誤りの枝の木と泡の深さは、元のリードで鎖ごとに数え直す (間引いた索引では比が崩れ、鎖の偏りも見えない)
            var l_深さ計 = new OriginalDepthMeter(l_kmerインデックス, KmerCounting.Get_ファイル群(p_引数).Select(x => x.A_パス));
            // 切ったまま残すはずの泡は、元のリードの連鎖で株ごとにまとめて通す (多数側を通す書き方のときだけ)
            List<string> l_埋めた道 = [];
            List<string> l_渡りの枝 = [];
            List<string> l_浅い配列 = [];
            HashSet<string> l_数えられない泡 = new(StringComparer.Ordinal);
            var l_掃除の計測 = new StageTimer("clean graph");
            var l_刈ったunitig群 = TipClipper.Get_先端を刈ったunitig群(l_kmerインデックス, l_深さ計, p_引数.A_変異の書き方 == 変異の書き方.通す, out var l_潰した泡, out var l_変異, out var l_折り返し, l_Is小さいkの段 ? null : p_引数.A_ライブラリ群, p_引数.A_Isアンプリコン, l_埋めた道, l_渡りの枝, l_Is小さいkの段 ? null : l_浅い配列, l_数えられない泡);
            l_掃除の計測.Dispose();
            l_kmerインデックス.V_解放_控え();
            var l_unitig群 = FigureEightSplitter.Get_8の字を分けたunitig群(l_刈ったunitig群, p_引数.A_k長);
            if (l_Is小さいkの段)
            {
                return ([.. l_unitig群.Select(static x => new 形を決めた配列(x, 配列の形.断片))], [], l_組み上げのファイル群);
            }

            // 回文の真ん中で折り返し、配列とその逆相補が 1 本に繋がったものは、半分だけにする
            l_unitig群 = PalindromeCutter.Get_半分にした配列群(l_unitig群, out var l_半分にした長さ群);
            if (l_半分にした長さ群.Count > 0)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 途中で折り返して、同じ配列を逆向きにもう一度書いていた {l_半分にした長さ群.Count} 本を半分にした (元の長さ {string.Join(", ", l_半分にした長さ群)} bp)"));
            }

            List<string> l_リードで繋いだ所 = [];
            List<string> l_対で繋いだ所 = [];
            List<(ulong A_順, ulong A_逆)> l_頭の対群 = [];
            var l_対のライブラリ群 = p_引数.A_ライブラリ群.Where(static x => !string.IsNullOrWhiteSpace(x.A_逆リード)).ToList();
            if (p_引数.A_変異の書き方 == 変異の書き方.通す)
            {
                // k-1 塩基より長くリードより短い反復で切れた所は、両側の固有の配列を 1 本で含むリードで繋ぐ
                using (new StageTimer("spanning reads"))
                {
                    var l_ファイル群 = KmerCounting.Get_ファイル群(p_引数);
                    l_unitig群 = SpanningReadJoiner.Get_繋いだunitig群(l_unitig群, p_引数.A_k長, FastqReader.Get_生リード列([.. l_ファイル群.Select(static x => x.A_パス)]), () => FastqReader.Get_クオリティつきリード列(l_ファイル群), out l_リードで繋いだ所);
                }

                // それでも残る、入口と出口が 1 つずつの広いもつれは、道ごとのリードの支えで通す。まだ記録のないバブルも、少数側を別に残して通す
                using (new StageTimer("phase tangles"))
                {
                    l_変異 = BubblePhaser.Get_残りを通した変異(ref l_unitig群, p_引数.A_k長, l_深さ計, l_変異, p_引数.A_ライブラリ群, l_数えられない泡);
                }

                // 短い反復で道が分かれ、またぐリードもない所は、リード対で隣を決めて、ただ 1 つの道で繋ぐ
                if (p_引数.A_Hasペア)
                {
                    using var l_対の計測 = new StageTimer("pair links");
                    l_unitig群 = PairLinkJoiner.Get_繋いだunitig群(l_unitig群, p_引数.A_k長, () => FastqReader.Get_全ペア塩基列(l_対のライブラリ群), x => [.. l_深さ計.Get_深さ群(x).Select(static y => y.A_合計)], out l_対で繋いだ所, l_頭の対群);
                }

                // 株の違いが長く続いて枝が長くなったバブルを通す (長い反復の 2 つのコピーと同じ形なので、リード対で反復を解いた後に残ったものだけ)
                using (new StageTimer("phase long bubbles"))
                {
                    l_変異 = BubblePhaser.Get_残りを通した変異(ref l_unitig群, p_引数.A_k長, l_深さ計, l_変異, p_引数.A_ライブラリ群, l_数えられない泡, BubblePopper.C_通す泡の長さの倍率);
                }

                // リードが数本しかない浅い所は、行き止まりの近くのリードだけで、k を下げて辿って繋ぐ
                using (new StageTimer("small k gaps"))
                {
                    l_unitig群 = SmallKGapJoiner.Get_繋いだunitig群(l_unitig群, p_引数.A_k長, SmallKGapJoiner.Get_対群(p_引数), x => [.. l_深さ計.Get_深さ群(x).Select(static y => y.A_合計)], Math.Max(1, p_引数.A_スレッド数), out var l_kを下げて繋いだ所);
                    l_埋めた道.AddRange(l_kを下げて繋いだ所);
                }

                // 道のない端どうしでも、リード対で相手が決まり、配列が 1 通りに重なるなら、重なりで繋ぐ
                if (p_引数.A_Hasペア)
                {
                    using var l_重なりの計測 = new StageTimer("pair overlaps");
                    l_unitig群 = PairOverlapJoiner.Get_繋いだ配列群(l_unitig群, p_引数.A_k長, Get_控えた頭の対群, () => FastqReader.Get_生リード列([.. KmerCounting.Get_ファイル群(p_引数).Select(static x => x.A_パス)]), x => [.. l_深さ計.Get_深さ群(x).Select(static y => y.A_合計)], Math.Max(1, p_引数.A_スレッド数), out var l_重なりで繋いだ所);
                    l_対で繋いだ所.AddRange(l_重なりで繋いだ所);
                }

                // 別々の段で通した相のブロックが隣り合う所は、連鎖を見直して、本体を同じ株の道にそろえる
                using (new StageTimer("align phase blocks"))
                {
                    List<string> l_潰して残した道 = [.. l_潰した泡.Select(static x => x.A_残した道)];
                    l_変異 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異, p_引数.A_ライブラリ群, Math.Max(1, p_引数.A_スレッド数), l_埋めた道, l_リードで繋いだ所, l_対で繋いだ所, l_渡りの枝, l_浅い配列, l_折り返し, l_潰して残した道);
                    l_潰した泡 = [.. l_潰した泡.Select((x, i) => x with { A_残した道 = l_潰して残した道[i] })];
                }
            }

            List<形を決めた配列> l_配列群;
            using (new StageTimer("topology"))
            {
                // 深さは間引く前のリードで測る (間引いたリードでは深さが目標へ揃い、末端反復の段差も混入の浅さも見えなくなる)
                var l_元のファイル群 = KmerCounting.Get_ファイル群(p_引数);
                l_配列群 = CircularGenomeResolver.Get_形を決めた配列群(l_unitig群, l_kmerインデックス, l_元のファイル群, Tn5Sniffer.IsTn5(l_元のファイル群.Select(static x => x.A_パス)), p_引数.A_Isアンプリコン);
            }

            using (new StageTimer("annotate sequences"))
            {
                var l_潰して残した索引 = new PathLocator(l_潰した泡.Select(static x => x.A_残した道));
                var (l_折り返しの索引, l_埋めた索引, l_浅い索引) = (new PathLocator(l_折り返し), new PathLocator(l_埋めた道), new PathLocator(l_浅い配列));
                var (l_渡りの索引, l_リードの索引, l_対の索引) = (new PathLocator(l_渡りの枝), new PathLocator(l_リードで繋いだ所), new PathLocator(l_対で繋いだ所));
                l_配列群 = [.. l_配列群.Select(x => x with { A_潰した泡数 = Get_含む数(x, l_潰して残した索引, p_引数.A_k長), A_折り返し数 = Get_含む数(x, l_折り返しの索引, p_引数.A_k長), A_埋めた数 = Get_含む数(x, l_埋めた索引, p_引数.A_k長), A_浅い配列の数 = Get_含む数(x, l_浅い索引, p_引数.A_k長), A_渡りの枝の数 = Get_含む数(x, l_渡りの索引, p_引数.A_k長), A_リードで繋いだ数 = x.A_配列.Length >= SpanningReadJoiner.C_長さの倍数 * p_引数.A_k長 ? Get_含む数(x, l_リードの索引, p_引数.A_k長) : 0, A_対で繋いだ数 = Get_含む数(x, l_対の索引, p_引数.A_k長) })];
            }

            // 繋いだ所を、またぐリード対の数と距離で点検する (アンプリコンは断片の端がプライマーに揃い、見込みが立たない)
            HashSet<string> l_点検する所 = [.. l_埋めた道, .. l_リードで繋いだ所, .. l_対で繋いだ所];
            if (p_引数.A_変異の書き方 == 変異の書き方.通す && p_引数.A_Hasペア && !p_引数.A_Isアンプリコン && l_点検する所.Count > 0)
            {
                using var l_点検の計測 = new StageTimer("pair check");
                l_配列群 = Get_点検した配列群(l_配列群, l_点検する所, p_引数.A_k長, Get_控えた頭の対群());
            }

            // 間の塩基が決まらずに切れたままの端に、リード対で決まる隣の番号を書く
            if (p_引数.A_変異の書き方 == 変異の書き方.通す && p_引数.A_Hasペア)
            {
                using var l_隣の計測 = new StageTimer("neighbors");
                l_配列群 = NeighborMarker.Get_印を付けた配列群(l_配列群, p_引数.A_k長, Get_控えた頭の対群(), x => [.. l_深さ計.Get_深さ群(x).Select(static y => y.A_合計)], p_引数.A_Isアンプリコン);
            }

            return (l_配列群, l_変異, l_組み上げのファイル群);

            // 前の段で読んでいれば、読み直さない
            List<(ulong A_順, ulong A_逆)> Get_控えた頭の対群()
            {
                if (l_頭の対群.Count == 0)
                {
                    l_頭の対群.AddRange(PairLinkJoiner.Get_頭の対群(FastqReader.Get_全ペア塩基列(l_対のライブラリ群)));
                }

                return l_頭の対群;
            }
        }

        /// <summary>
        /// 繋いだ所をリード対で点検し、疑わしい所の位置を配列に付ける (配列は変えない)
        /// </summary>
        /// <param name="p_配列群">形を決めた配列群</param>
        /// <param name="p_繋いだ所">繋いだ所の配列</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_頭の対群">リード対の、頭の目印を詰めた値</param>
        /// <returns>位置を付けた配列群</returns>
        private static List<形を決めた配列> Get_点検した配列群(List<形を決めた配列> p_配列群, HashSet<string> p_繋いだ所, int p_k長, List<(ulong A_順, ulong A_逆)> p_頭の対群)
        {
            var l_結果群 = PairDistanceChecker.Get_点検の結果群([.. p_配列群.Select(static x => x.A_配列)], [.. p_配列群.Select(static x => x.A_形 == 配列の形.環状)], p_繋いだ所, p_k長, p_頭の対群);
            var l_疑わしい所 = l_結果群.Where(static x => x.A_Is疑わしい).ToLookup(static x => x.A_配列番号);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 繋いだ所 {l_結果群.Count} か所をリード対で点検した: 合わない {l_結果群.Count(static x => x.A_Is疑わしい)} か所、またぐ対が足りず見えない {l_結果群.Count(static x => x.A_判定 == 点検の判定.見えない)} か所"));
            Logger.V_出力_そのまま($"[Debug] 点検した所 (配列:位置:判定): {string.Join(' ', l_結果群.Select(static x => FormattableString.Invariant($"{x.A_配列番号 + 1}:{x.A_位置}:{x.A_判定}")))}");
            foreach (var l_結果 in l_結果群.Where(static x => x.A_Is疑わしい))
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 配列 {l_結果.A_配列番号 + 1} の {l_結果.A_位置} 番の繋ぎは、リード対と合わない ({(l_結果.A_判定 == 点検の判定.対がない ? "またぐ対がない" : "対の数と距離が、長さの違う並びと合う")}。見込み {l_結果.A_見込み:F0} 組、実際 {l_結果.A_実際} 組、長さのずれの見積もり {l_結果.A_ずれ} bp)"));
            }

            return [.. p_配列群.Select((x, y) => x with { A_疑わしい繋ぎの位置群 = [.. l_疑わしい所[y].Select(static z => z.A_位置).Distinct().Order()] })];
        }

        /// <summary>
        /// リードが k に近い長さしかないライブラリで、組み上げより小さい k の索引を作り、組み上げで拾えなかった少数側の違いを拾い直す
        /// </summary>
        /// <remarks>
        /// 挿入の短いライブラリを切ると、リード 1 本から k-mer が数個しか取れず、間引いた後の控えに少数側の k-mer がほとんど残らない。
        /// 小さい k なら同じリードから k-mer が何倍も取れるので、間引いたリードで数え直して控えを作り、組み上げた配列 (多数側) から分かれる少数側を探す。
        /// 判定はいつもどおり元のリードを小さい k で数えて決める (間引きは少数側のリードを残しやすいので、見つける段の数えは割合に使わない)。
        /// 元のリードは対の両方を数えるので、重なる対では 1 つの断片が 2 回数えられる (割合は本道も同じに膨らむので崩れない)。
        /// PCR の誤りや断片単位の作り物は両方の鎖に出るので、鎖の偏りでは除けない。
        /// 組み上げの配列にも索引にも戻さないので、繋がりは変わらない。多数側を通す書き方のときだけ使う。
        /// </remarks>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_配列群">形を決めた配列群 (少数側を足す前)</param>
        /// <param name="p_変異">組み上げで残した少数側の違い (同じ違いは拾い直さない)</param>
        /// <param name="p_ファイル群">組み上げに使ったリードのファイル (間引いたならそのファイル)</param>
        /// <returns>拾い直した少数側の違い (起動の条件に当たらなければ空)</returns>
        private static List<変異の泡> Get_短いリードで拾い直した変異(Parameters p_引数, string p_一時ディレクトリ, List<形を決めた配列> p_配列群, List<変異の泡> p_変異, List<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            if (p_引数.A_変異の書き方 != 変異の書き方.通す || KmerLengthSelector.Get_短いリードの拾い直しのk長(p_引数.A_k長, p_引数.A_ライブラリのリード長) is not { } l_k長)
            {
                return [];
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] リードが k に近い長さ (切った後の中央値 {p_引数.A_ライブラリのリード長.Max()} bp、k={p_引数.A_k長}) なので、少数派の違いを k={l_k長} でも拾い直す"));
            using var l_計測 = new StageTimer($"short-read rescue k={l_k長}");
            // 数え直しでカットオフが書き換わるので、組み上げのカットオフに戻す
            var l_組み上げのカットオフ = p_引数.A_kmerカットオフ;
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(Path.Combine(p_一時ディレクトリ, C_短いリードの拾い直しのkmer作業ディレクトリ名), l_k長, p_ファイル群, p_引数);
            var l_カットオフ = p_引数.A_kmerカットオフ;
            p_引数.Set_推定kmerカットオフ(l_組み上げのカットオフ);
            l_索引.V_適用_カットオフ(l_カットオフ, MinorPathRescuer.C_控えの下限);

            // 少数側の k-mer が本体の別の所 (分節の間や反復) に出るなら、写しを違いとみないよう捨てる
            var l_unitig群 = p_配列群.Select(static x => x.A_配列).ToList();
            HashSet<int> l_本体の鍵 = [];
            foreach (var l_配列 in l_unitig群)
            {
                l_本体の鍵.UnionWith(MinorPathRescuer.Get_kmer群(l_配列, l_k長).Select(MinorPathRescuer.Get_kmerの鍵));
            }

            HashSet<string> l_除く = new(StringComparer.Ordinal);
            foreach (var l_泡 in p_変異.Where(x => x.A_少数側の道.Length >= l_k長))
            {
                l_除く.UnionWith(MinorPathRescuer.Get_kmer群(l_泡.A_少数側の道, l_k長));
            }

            var l_深さ計 = new OriginalDepthMeter(l_索引, KmerCounting.Get_ファイル群(p_引数).Select(x => x.A_パス));
            return MinorPathRescuer.Get_拾い直した変異(l_unitig群, l_索引, l_深さ計, l_除く, l_本体の鍵, p_Is信頼の枝も見る: true);
        }

        /// <summary>
        /// k-mer を数えてカットオフを決めた索引を作る (深さが目標を大きく超えるなら、リードを間引いて数え直す)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_リード長">観測したリード長、分からなければ null</param>
        /// <param name="p_前の段の配列群">索引に k-mer を足す、前の段の小さい k で組んだ配列群 (なければ null)</param>
        /// <param name="p_ファイル群">組み上げに使うリードのファイル (間引いたらそのファイル)</param>
        /// <returns>カットオフを決めた (まだ掛けていない) 索引</returns>
        private static TrustedKmerIndex Get_組み上げに使う索引(Parameters p_引数, string p_一時ディレクトリ, int? p_リード長, IReadOnlyList<string>? p_前の段の配列群, out List<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            // 間引くなら 1 回目の数えからはカットオフを決めない (間引いた後に数え直して決めるため、使わない値を記録しない)
            var l_索引 = KmerCounting.Get_カットオフを決めた索引_リードペア(Path.Combine(p_一時ディレクトリ, C_kmer作業ディレクトリ名), p_引数.A_k長, p_引数, p_Is進行状況出力: true, p_Isカットオフを決めずに返す: x => ReadNormalizer.Is間引く(ReadNormalizer.Get_深さの見積り(x.Get_出現回数ヒストグラム()), p_引数.A_間引き深さ));
            p_ファイル群 = KmerCounting.Get_ファイル群(p_引数);
            var l_深さ = ReadNormalizer.Get_深さの見積り(l_索引.Get_出現回数ヒストグラム());
            if (!ReadNormalizer.Is間引く(l_深さ, p_引数.A_間引き深さ))
            {
                var l_Is段を踏む = p_前の段の配列群 is null && KmerLadder.Is働く(p_引数, l_深さ);
                if (!l_Is段を踏む && p_前の段の配列群 is not { Count: > 0 })
                {
                    return l_索引;
                }

                var l_足す元 = l_Is段を踏む ? Get_小さいkで組んだ配列群(p_引数, p_一時ディレクトリ, p_リード長, l_深さ) : p_前の段の配列群!;
                if (l_足す元.Count == 0)
                {
                    return l_索引;
                }

                List<string> l_区間群;
                using (l_索引)
                {
                    l_索引.V_適用_カットオフ(p_引数.A_kmerカットオフ);
                    l_区間群 = KmerLadder.Get_足りない区間群(l_足す元, l_索引, p_引数.A_k長);
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] k={p_引数.A_k長} の k-mer が足りずに途切れる {l_区間群.Count} 区間 (合わせて {l_区間群.Sum(x => (long)(x.Length - p_引数.A_k長 + 1)):N0} 個の k-mer) を、小さい k で組んだ配列から足した"));
                return Get_前の段を足した索引(p_引数, p_一時ディレクトリ, p_ファイル群, l_区間群);
            }

            long l_残した数;
            long l_総数;
            long l_段差の数;
            using (l_索引)
            using (new StageTimer($"thinning k={p_引数.A_k長}"))
            {
                l_索引.V_適用_カットオフ(KmerCounting.C_門を使うカットオフの下限);
                p_ファイル群 = ReadNormalizer.Get_間引いたファイル群(p_引数, l_索引, Path.Combine(p_一時ディレクトリ, C_間引いたリードの置き場所名), p_引数.A_間引き深さ, out l_残した数, out l_総数, out l_段差の数);
            }

            Logger.V_出力(メッセージID.深さを間引いた, l_深さ, p_引数.A_間引き深さ, l_残した数, l_総数);
            if (l_段差の数 > 0L)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 深さの段差をまたぐリード (組) {l_段差の数:N0} 本 ({100D * l_段差の数 / Math.Max(1L, l_総数):F1}%) は、浅い側の深さで残すかを決めた"));
            }

            return KmerCounting.Get_カットオフを決めた索引(Path.Combine(p_一時ディレクトリ, C_間引いた後のkmer作業ディレクトリ名), p_引数.A_k長, p_ファイル群, p_引数);
        }

        /// <summary>
        /// 浅いデータを小さい k から順に組み、最後の段の配列群を返す
        /// </summary>
        /// <param name="p_引数">実行時引数 (変えない)</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_リード長">観測したリード長、分からなければ null</param>
        /// <param name="p_深さ">組み上げの k での、k-mer の深さの見積り</param>
        /// <returns>組み上げの k の索引に足す配列群 (段をやめたら空)</returns>
        private static List<string> Get_小さいkで組んだ配列群(Parameters p_引数, string p_一時ディレクトリ, int? p_リード長, ulong p_深さ)
        {
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 深さが約 {p_深さ} 倍と浅いので、小さい k ({string.Join(C_項目区切り, KmerLadder.C_段群.Select(static x => x.A_k長))}) から順に組み、できた配列の k-mer を次の k に足す"));
            List<string> l_配列群 = [];
            foreach (var (l_k長, l_カットオフ) in KmerLadder.C_段群)
            {
                using var l_計測 = new StageTimer($"ladder k={l_k長}");
                var l_置き場 = Path.Combine(p_一時ディレクトリ, C_小さいkの作業ディレクトリ名, FormattableString.Invariant($"k{l_k長}"));
                _ = Directory.CreateDirectory(l_置き場);
                var (l_形群, _, _) = Get_形を決めた配列群と変異(p_引数.Get_kを変えた写し(l_k長, l_カットオフ), l_置き場, p_リード長, l_配列群);
                if (l_形群.Count == 0)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] k={l_k長} の段で使える配列がないか、ウイルスのゲノムより多くの k-mer (上限 {KmerLadder.C_残るkmerの上限:N0} 個) が残ったので、小さい k から組むのをやめた"));
                    return [];
                }

                l_配列群 = KmerLadder.Get_使う配列群(l_形群.Select(static x => x.A_配列), l_k長, p_引数.A_k長);
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] k={l_k長} の段で {l_配列群.Count} 本 (合わせて {l_配列群.Sum(static x => (long)x.Length):N0} bp) を組んだ"));
            }

            return l_配列群;
        }

        /// <summary>
        /// 決まったカットオフのまま、前の段の配列の k-mer をカットオフと同じ回数だけ足して数え直した索引を作る
        /// </summary>
        /// <param name="p_引数">カットオフの決まった実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_ファイル群">リードのファイルのパスと Phred オフセット</param>
        /// <param name="p_配列群">足す区間の配列群</param>
        /// <returns>まだカットオフを掛けていない索引</returns>
        private static TrustedKmerIndex Get_前の段を足した索引(Parameters p_引数, string p_一時ディレクトリ, List<(string A_パス, int A_Phredオフセット)> p_ファイル群, IReadOnlyList<string> p_配列群)
        {
            var l_置き場 = Path.Combine(p_一時ディレクトリ, C_小さいkの作業ディレクトリ名);
            _ = Directory.CreateDirectory(l_置き場);
            var l_足すパス = Path.Combine(l_置き場, FormattableString.Invariant($"to_k{p_引数.A_k長}.fastq"));
            KmerLadder.V_書き出し(p_配列群, p_引数.A_kmerカットオフ, l_足すパス);
            return KmerCounting.Get_カットオフを決めた索引(Path.Combine(l_置き場, FormattableString.Invariant($"count_k{p_引数.A_k長}")), p_引数.A_k長, [.. p_ファイル群, (l_足すパス, KmerLadder.C_Phredオフセット)], p_引数.Get_kを変えた写し(p_引数.A_k長, p_引数.A_kmerカットオフ));
        }

        /// <summary>
        /// FASTA の見出しを作る (番号・長さ・形)
        /// </summary>
        /// <param name="p_番号">1 から始まる番号</param>
        /// <param name="p_配列">形を決めた配列</param>
        /// <returns>見出し ('>' は含まない)</returns>
        public static string Get_見出し(int p_番号, 形を決めた配列 p_配列)
        {
            var l_見出し = new StringBuilder(FormattableString.Invariant($"{p_番号} length={p_配列.A_配列.Length}"));
            _ = p_配列.A_形 switch
            {
                配列の形.環状 => l_見出し.Append(" circular=true"),
                配列の形.末端反復 => l_見出し.Append(FormattableString.Invariant($" topology=linear terminal_repeat={p_配列.A_末端反復長}")).Append(p_配列.A_Is深さで決めた ? " terminal_repeat_source=depth ends=approximate" : string.Empty),
                配列の形.線状 => l_見出し.Append(" topology=linear"),
                配列の形.保留 => l_見出し.Append(" topology=unresolved"),
                // 少数派の配列は親の一部を言い直したものなので、形を言わない
                _ => p_配列.A_少数側 is null ? l_見出し.Append(" topology=unknown") : l_見出し,
            };
            if (p_配列.A_混入 is { } l_混入)
            {
                if (l_混入.A_相対深さ is { } l_深さ)
                {
                    _ = l_見出し.Append(FormattableString.Invariant($" relative_depth={l_深さ:F2}"));
                }

                _ = l_見出し.Append(FormattableString.Invariant($" component={l_混入.A_成分番号}"));
                if (l_混入.A_Is本体グループ)
                {
                    _ = l_見出し.Append(" main_group=yes");
                }

                if (l_混入.A_Is混入の疑い)
                {
                    _ = l_見出し.Append(" contamination=suspected");
                }
            }

            if (p_配列.A_潰した泡数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" collapsed_bubbles={p_配列.A_潰した泡数}"));
            }

            if (p_配列.A_折り返し数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" foldback_tips={p_配列.A_折り返し数}"));
            }

            if (p_配列.A_渡りの枝の数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" junction_tips={p_配列.A_渡りの枝の数}"));
            }

            if (p_配列.A_埋めた数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" filled={p_配列.A_埋めた数}"));
            }

            if (p_配列.A_浅い配列の数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" shallow={p_配列.A_浅い配列の数}"));
            }

            if (p_配列.A_Is残りから組んだ)
            {
                _ = l_見出し.Append(" leftover=true");
            }

            if (p_配列.A_リードで繋いだ数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" spanned={p_配列.A_リードで繋いだ数}"));
            }

            if (p_配列.A_対で繋いだ数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" paired={p_配列.A_対で繋いだ数}"));
            }

            if (p_配列.A_疑わしい繋ぎの位置群.Count > 0)
            {
                _ = l_見出し.Append(" suspect_joins=").AppendJoin(',', p_配列.A_疑わしい繋ぎの位置群);
            }

            if (p_配列.A_前の隣 is { } l_前)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" prev={l_前.A_番号}{(l_前.A_Is逆 ? '-' : '+')} prev_pairs={l_前.A_組数}"));
            }

            if (p_配列.A_次の隣 is { } l_次)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" next={l_次.A_番号}{(l_次.A_Is逆 ? '-' : '+')} next_pairs={l_次.A_組数}"));
            }

            if (p_配列.A_継ぎ目 is { } l_継ぎ目)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" junction_of={l_継ぎ目.A_番号} junction_at={l_継ぎ目.A_手前の位置},{l_継ぎ目.A_先の位置} junction_type={(l_継ぎ目.A_Is逆 ? "inverted" : "direct")}"));
            }

            if (p_配列.A_少数側の数 > 0)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" variants={p_配列.A_少数側の数}"));
            }

            // 通した少数側の割合の合計が半分を超えると、多数側の塩基をすべて持つ株が半分以上いるとは言えない (株が混ざっているかもしれない)
            if (p_配列.A_少数側の割合の合計 > C_混ざりの恐れの割合の合計)
            {
                _ = l_見出し.Append(" mixture=possible");
            }

            if (p_配列.A_変異の枝 is { } l_枝)
            {
                _ = l_見出し.Append(FormattableString.Invariant($" variant=branch variant_fraction={l_枝.A_割合:F3} bubble={l_枝.A_泡番号}"));
            }

            if (p_配列.A_少数側 is { } l_少数側)
            {
                _ = l_見出し.Append(" variant=minor");
                if (l_少数側.A_親番号 is { } l_親)
                {
                    _ = l_見出し.Append(FormattableString.Invariant($" variant_of={l_親} variant_at={l_少数側.A_位置}"));
                }

                _ = l_見出し.Append(FormattableString.Invariant($" variant_fraction={l_少数側.A_割合:F3} variant_type={Get_違いの種類名(l_少数側.A_種類)}"));
                if (l_少数側.A_Is拾い直した)
                {
                    _ = l_見出し.Append(" rescued=true");
                }

                if (l_少数側.A_相のブロック is { } l_ブロック)
                {
                    _ = l_見出し.Append(FormattableString.Invariant($" phase_block={l_ブロック}")).Append(l_少数側.A_Is同点 ? " phase_tie=true" : string.Empty);
                }

                if (l_少数側.A_Is根拠が薄い)
                {
                    _ = l_見出し.Append(" variant_evidence=low");
                }
            }

            return l_見出し.ToString();
        }

        /// <summary>
        /// 見出しに書く違いの種類の綴り
        /// </summary>
        /// <param name="p_種類">違いの種類</param>
        /// <returns>綴り</returns>
        private static string Get_違いの種類名(泡の種類 p_種類)
        {
            return p_種類 switch
            {
                泡の種類.置換 => "substitution",
                泡の種類.ホモポリマー => "homopolymer",
                _ => "other",
            };
        }

        /// <summary>
        /// 少数派の違いを拾える割合の下限をログに書く (k-mer のカットオフより浅い少数側は、組み上げに使う k-mer から落ちる)
        /// </summary>
        /// <param name="p_深さ">組み上げに使う索引の k-mer の深さの見積り</param>
        /// <param name="p_カットオフ">k-mer のカットオフ</param>
        /// <param name="p_Is拾い直す">カットオフ未満の少数側を拾い直すか (多数側を通す書き方)</param>
        private static void V_出力_少数派の下限(ulong p_深さ, ulong p_カットオフ, bool p_Is拾い直す)
        {
            // 深さの見積りが宿主などに引っ張られて本体の深さを表さないときは、意味のある目安にならないので書かない
            var l_下限 = Math.Max(Consts.変異の最小割合, (double)p_カットオフ / p_深さ);
            if (l_下限 >= 1D)
            {
                return;
            }

            Logger.V_出力(p_Is拾い直す ? メッセージID.少数派の下限_拾い直す : メッセージID.少数派の下限, l_下限 * 100D, p_カットオフ, (double)p_深さ, Consts.変異の最小割合 * 100D);
        }

        /// <summary>
        /// 多数側を通した泡の少数側を、親 (多数側を含む配列) を指す別の配列として後ろに足し、切ったまま残した泡の枝に印を付ける
        /// </summary>
        /// <remarks>
        /// 少数側は泡の枝そのもの (前後へは延ばさない。延ばすと、繋がりの根拠のない多数側の配列が付く) を、親の向きに揃えて書く。
        /// 足した配列は、環の形・混入・本体グループの判定には入らない (親に付く注記として扱う)。並びは親の番号、親の中の位置の順。
        /// </remarks>
        /// <param name="p_配列群">形を決めた配列群</param>
        /// <param name="p_変異">本物の違いとみた泡</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>印を付け、少数側を後ろに足した配列群</returns>
        public static List<形を決めた配列> Get_少数側を足した配列群(List<形を決めた配列> p_配列群, IReadOnlyList<変異の泡> p_変異, int p_k長)
        {
            var l_結果 = new List<形を決めた配列>(p_配列群);
            var l_泡番号 = 0;
            foreach (var l_泡 in p_変異.Where(static x => !x.A_Is通した))
            {
                l_泡番号++;
                foreach (var (l_道, l_割合) in new[] { (l_泡.A_多数側の道, 1D - l_泡.A_割合), (l_泡.A_少数側の道, l_泡.A_割合), })
                {
                    var l_逆 = Util.V_逆相補(l_道);
                    var l_番 = l_結果.FindIndex(x => x.A_少数側 is null && x.A_変異の枝 is null && (string.Equals(x.A_配列, l_道, StringComparison.Ordinal) || string.Equals(x.A_配列, l_逆, StringComparison.Ordinal)));
                    if (l_番 >= 0)
                    {
                        l_結果[l_番] = l_結果[l_番] with { A_変異の枝 = new 変異の枝の印(l_泡番号, l_割合) };
                    }
                }
            }

            List<形を決めた配列> l_少数側群 = [];
            var l_数 = new int[l_結果.Count];
            var l_割合の合計 = new double[l_結果.Count];
            foreach (var l_泡 in p_変異.Where(static x => x.A_Is通した))
            {
                var (l_親, l_位置, l_少数側) = Get_親と位置(l_結果, l_泡, p_k長);
                if (l_親 is { } l_親番)
                {
                    l_数[l_親番]++;
                    l_割合の合計[l_親番] += l_泡.A_割合;
                }

                l_少数側群.Add(new 形を決めた配列(l_少数側, 配列の形.断片) { A_少数側 = new 少数側の印(l_親 + 1, l_位置, l_泡.A_割合, l_泡.A_種類, l_泡.A_Is拾い直した, l_泡.A_相のブロック, l_泡.A_Is同点, l_泡.A_Is根拠が薄い) });
            }

            for (var l_番 = 0; l_番 < l_結果.Count; l_番++)
            {
                if (l_数[l_番] > 0)
                {
                    l_結果[l_番] = l_結果[l_番] with { A_少数側の数 = l_数[l_番], A_少数側の割合の合計 = l_割合の合計[l_番] };
                }
            }

            l_結果.AddRange(l_少数側群.OrderBy(static x => x.A_少数側!.A_親番号 ?? int.MaxValue).ThenBy(static x => x.A_少数側!.A_位置 ?? int.MaxValue).ThenBy(static x => x.A_配列, StringComparer.Ordinal));
            return l_結果;
        }

        /// <summary>
        /// 多数側の道を含む配列と、その中で最初に違う塩基の位置を探す
        /// </summary>
        /// <param name="p_配列群">形を決めた配列群</param>
        /// <param name="p_泡">多数側を通した泡</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>親の添え字 (0 から、なければ null)、位置 (1 から)、親の向きに揃えた少数側の配列</returns>
        private static (int? A_親, int? A_位置, string A_少数側) Get_親と位置(List<形を決めた配列> p_配列群, 変異の泡 p_泡, int p_k長)
        {
            for (var l_番 = 0; l_番 < p_配列群.Count; l_番++)
            {
                var l_親 = p_配列群[l_番];
                // 環では継ぎ目を跨ぐ道も探すため、先頭を末尾に足して探す
                var l_探す = l_親.A_形 == 配列の形.環状 ? l_親.A_配列 + l_親.A_配列[..Math.Min(l_親.A_配列.Length, p_泡.A_多数側の道.Length + p_k長)] : l_親.A_配列;
                foreach (var (l_多数, l_少数) in new[] { (p_泡.A_多数側の道, p_泡.A_少数側の道), (Util.V_逆相補(p_泡.A_多数側の道), Util.V_逆相補(p_泡.A_少数側の道)), })
                {
                    var l_始まり = l_探す.IndexOf(l_多数, StringComparison.Ordinal);
                    if (l_始まり < 0)
                    {
                        continue;
                    }

                    var l_違い = 0;
                    while (l_違い < Math.Min(l_多数.Length, l_少数.Length) && l_多数[l_違い] == l_少数[l_違い])
                    {
                        l_違い++;
                    }

                    return (l_番, ((l_始まり + l_違い) % l_親.A_配列.Length) + 1, l_少数);
                }
            }

            return (null, null, p_泡.A_少数側の道);
        }

        /// <summary>
        /// 配列の中に、どちらかの向きで含まれる道の数
        /// </summary>
        /// <param name="p_配列">形を決めた配列</param>
        /// <param name="p_索引">探す道の索引</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>含まれる道の数 (環では継ぎ目を跨ぐものも数える)</returns>
        public static int Get_含む数(形を決めた配列 p_配列, PathLocator p_索引, int p_k長)
        {
            return p_索引.A_Is空 ? 0 : p_索引.Get_位置群(p_配列.A_形 == 配列の形.環状 ? p_配列.A_配列 + p_配列.A_配列[..Math.Min(p_配列.A_配列.Length, 2 * p_k長)] : p_配列.A_配列).Count;
        }

        /// <summary>
        /// 一時ディレクトリから、成果物とログ以外の中間ファイルを消す
        /// </summary>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        private static void V_削除_中間ファイル(string p_一時ディレクトリ)
        {
            foreach (var l_名前 in new[] { C_kmer作業ディレクトリ名, C_塩基列控えの置き場所名, C_間引いたリードの置き場所名, C_間引いた後のkmer作業ディレクトリ名, C_残りのkmer作業ディレクトリ名, C_上げたkの作業ディレクトリ名, AdapterTrimmer.C_置き場所名, })
            {
                var l_パス = Path.Combine(p_一時ディレクトリ, l_名前);
                if (Directory.Exists(l_パス))
                {
                    Directory.Delete(l_パス, recursive: true);
                }
            }
        }

        #endregion
    }
}
