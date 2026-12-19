using System.Text;
using Tsugiki.Commons;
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
        /// 出力先が既にあるときのメッセージ
        /// </summary>
        private const string C_出力先が既にあるメッセージ = "Output directory already exists; choose a new -t directory";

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

            var l_引数 = ArgumentsReader.Get_実行時引数(p_引数列);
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
            Logger.V_出力_そのまま(l_引数.ToString());
            Logger.V_出力_タイムスタンプ();
            V_書き出し_unitig(l_引数, l_一時ディレクトリ, l_リード長);
            if (l_引数.A_Is一時ディレクトリ削除)
            {
                V_削除_中間ファイル(l_一時ディレクトリ);
            }

            Logger.V_出力(メッセージID.開発中);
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
            foreach (var l_入力 in p_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }))
            {
                if (!string.IsNullOrWhiteSpace(l_入力) && Path.GetFullPath(l_入力).StartsWith(l_絶対作業パス, StringComparison.OrdinalIgnoreCase))
                {
                    throw new ArgumentException(C_入力配置の制約メッセージ);
                }
            }

            if (Path.Exists(l_一時ディレクトリ))
            {
                Logger.V_出力(メッセージID.一時ディレクトリが既にある, p_引数.A_一時ディレクトリ);
                Logger.V_出力(メッセージID.パスの確認);
                throw new IOException(C_出力先が既にあるメッセージ);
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
            Logger.V_出力(メッセージID.kmerインデックス構築開始);
            using var l_kmerインデックス = Get_組み上げに使う索引(p_引数, p_一時ディレクトリ, out _);
            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.kmerカットオフ適用);
            using (new StageTimer($"cutoff k={p_引数.A_k長}"))
            {
                l_kmerインデックス.V_適用_カットオフ(p_引数.A_kmerカットオフ);
            }

            KmerHistogram.V_出力_スペクトル(l_kmerインデックス.A_出現回数ヒストグラム, p_引数.A_k長, p_リード長);
            l_kmerインデックス.V_解放_控え();
            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.Unitig構築開始);
            // 誤りの枝の木と泡の深さは、元のリードで鎖ごとに数え直す (間引いた索引では比が崩れ、鎖の偏りも見えない)
            var l_深さ計 = new OriginalDepthMeter(l_kmerインデックス, KmerCounting.Get_ファイル群(p_引数).Select(x => x.A_パス));
            var l_unitig群 = FigureEightSplitter.Get_8の字を分けたunitig群(TipClipper.Get_先端を刈ったunitig群(l_kmerインデックス, l_深さ計, out var l_潰した泡), p_引数.A_k長);
            List<形を決めた配列> l_配列群;
            using (new StageTimer("topology"))
            {
                // 深さは間引く前のリードで測る (間引いたリードでは深さが目標へ揃い、末端反復の段差も混入の浅さも見えなくなる)
                var l_元のファイル群 = KmerCounting.Get_ファイル群(p_引数);
                l_配列群 = CircularGenomeResolver.Get_形を決めた配列群(l_unitig群, l_kmerインデックス, l_元のファイル群, Tn5Sniffer.IsTn5(l_元のファイル群.Select(static x => x.A_パス)));
            }

            l_配列群 = [.. l_配列群.Select(x => x with { A_潰した泡数 = Get_潰した泡の数(x, l_潰した泡, p_引数.A_k長) })];

            var l_出力パス = Path.Combine(p_一時ディレクトリ, Consts.Unitigファイル名);
            using (var l_書き込み = new FastaWriter(l_出力パス))
            {
                for (var l_番号 = 0; l_番号 < l_配列群.Count; l_番号++)
                {
                    l_書き込み.V_書き込み(Get_見出し(l_番号 + 1, l_配列群[l_番号]), l_配列群[l_番号].A_配列);
                }
            }

            Logger.V_出力(メッセージID.Unitigを書き出した, l_配列群.Count, l_出力パス);
        }

        /// <summary>
        /// k-mer を数えてカットオフを決めた索引を作る (深さが目標を大きく超えるなら、リードを間引いて数え直す)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_ファイル群">組み上げに使うリードのファイル (間引いたらそのファイル)</param>
        /// <returns>カットオフを決めた (まだ掛けていない) 索引</returns>
        private static TrustedKmerIndex Get_組み上げに使う索引(Parameters p_引数, string p_一時ディレクトリ, out List<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            // 間引くなら 1 回目の数えからはカットオフを決めない (間引いた後に数え直して決めるため、使わない値を記録しない)
            var l_索引 = KmerCounting.Get_カットオフを決めた索引_リードペア(Path.Combine(p_一時ディレクトリ, C_kmer作業ディレクトリ名), p_引数.A_k長, p_引数, p_Is進行状況出力: true, p_Isカットオフを決めずに返す: x => ReadNormalizer.Is間引く(ReadNormalizer.Get_深さの見積り(x.Get_出現回数ヒストグラム()), p_引数.A_間引き深さ));
            p_ファイル群 = KmerCounting.Get_ファイル群(p_引数);
            var l_深さ = ReadNormalizer.Get_深さの見積り(l_索引.Get_出現回数ヒストグラム());
            if (!ReadNormalizer.Is間引く(l_深さ, p_引数.A_間引き深さ))
            {
                return l_索引;
            }

            long l_残した数;
            long l_総数;
            using (l_索引)
            using (new StageTimer($"thinning k={p_引数.A_k長}"))
            {
                l_索引.V_適用_カットオフ(KmerCounting.C_門を使うカットオフの下限);
                p_ファイル群 = ReadNormalizer.Get_間引いたファイル群(p_引数, l_索引, Path.Combine(p_一時ディレクトリ, C_間引いたリードの置き場所名), p_引数.A_間引き深さ, out l_残した数, out l_総数);
            }

            Logger.V_出力(メッセージID.深さを間引いた, l_深さ, p_引数.A_間引き深さ, l_残した数, l_総数);
            return KmerCounting.Get_カットオフを決めた索引(Path.Combine(p_一時ディレクトリ, C_間引いた後のkmer作業ディレクトリ名), p_引数.A_k長, p_ファイル群, p_引数);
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
                _ => l_見出し,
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

            return l_見出し.ToString();
        }

        /// <summary>
        /// 配列の中で、読み誤りとみて潰した泡の数 (残した道がどちらかの向きで含まれる数)
        /// </summary>
        /// <param name="p_配列">形を決めた配列</param>
        /// <param name="p_潰した泡">潰した泡</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>泡の数</returns>
        public static int Get_潰した泡の数(形を決めた配列 p_配列, IReadOnlyList<潰した泡> p_潰した泡, int p_k長)
        {
            if (p_潰した泡.Count == 0)
            {
                return 0;
            }

            // 環では継ぎ目を跨ぐ泡も数えるため、先頭を末尾に足して探す
            var l_配列 = p_配列.A_形 == 配列の形.環状 ? p_配列.A_配列 + p_配列.A_配列[..Math.Min(p_配列.A_配列.Length, 2 * p_k長)] : p_配列.A_配列;
            var l_逆 = Util.V_逆相補(l_配列);
            return p_潰した泡.Count(x => l_配列.Contains(x.A_残した道, StringComparison.Ordinal) || l_逆.Contains(x.A_残した道, StringComparison.Ordinal));
        }

        /// <summary>
        /// 一時ディレクトリから、成果物とログ以外の中間ファイルを消す
        /// </summary>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        private static void V_削除_中間ファイル(string p_一時ディレクトリ)
        {
            foreach (var l_名前 in new[] { C_kmer作業ディレクトリ名, C_塩基列控えの置き場所名, C_間引いたリードの置き場所名, C_間引いた後のkmer作業ディレクトリ名, AdapterTrimmer.C_置き場所名, })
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
