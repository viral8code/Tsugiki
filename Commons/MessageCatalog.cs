using Tsugiki.Models.Foundation;

namespace Tsugiki.Commons
{
    /// <summary>
    /// 言語ごとの文言表
    /// </summary>
    internal static class MessageCatalog
    {
        #region 定数

        /// <summary>
        /// 英語
        /// </summary>
        private static readonly Dictionary<メッセージID, string> C_辞書_英語 = new()
        {
            [メッセージID.Unitigを書き出した] = "[Info] Wrote {0} unitig(s) to {1}",
            [メッセージID.kmerインデックス構築開始] = "Building k-mer index",
            [メッセージID.kmerカットオフ適用] = "Applying k-mer cutoff",
            [メッセージID.Unitig構築開始] = "Constructing unitigs",
            [メッセージID.リード読込完了] = "Loaded {0} reads from {1}",
            [メッセージID.リード2の読込開始] = "Loading reverse reads file",
            [メッセージID.例外を無視_見出し] = "[Warning] The following exception will be ignored:",
            [メッセージID.例外を無視_メソッド] = "          Method: {0}",
            [メッセージID.停止_見出し] = "[Error] Execution stopped:",
            [メッセージID.停止_メソッド] = "        Method: {0}",
            [メッセージID.タイムスタンプ] = "[Log] {0:yyyy/MM/dd HH:mm:ss}",
            [メッセージID.Phred_明示指定と不一致] = "[Warning] Quality scores appear to be Phred{0}, but -p {1} was specified; honoring explicit setting (re-run with -p {2} if data is indeed Phred{3})",
            [メッセージID.Phred_自動判定] = "[Info] Auto-detected Phred offset as {0} from quality scores (observed ASCII range [{1}, {2}]); pass -p to override",
            [メッセージID.Phred_検査の警告] = "[Warning] Phred encoding check for {0}: {1}",
            [メッセージID.kmerカットオフ_混合モデル] = "[Info] Auto-selected k-mer cutoff as {0} (2-component mixture model cut at {5}, single-copy mean {1:0.#}, trust limit {2}, dispersion {3:0.##}, {4} EM iterations); pass -kc to override",
            [メッセージID.kmerカットオフ_谷が不明] = "[Info] Could not identify distinct histogram valley; keeping -kc {0}",
            [メッセージID.kmerカットオフ_スペクトル] = "[Info] Auto-selected k-mer cutoff as {0} from k-mer spectrum; pass -kc to override",
            [メッセージID.kmerヒストグラム] = "[Info] k-mer count histogram (count: distinct kmers): {0}",
            [メッセージID.スペクトルの谷が不明] = "[Info] Could not identify distinct histogram valley (spectrum may lack bimodal distribution)",
            [メッセージID.スペクトルの谷とピーク] = "[Info] k-mer spectrum: valley at count {0} ({1} distinct kmers), single-copy peak at count {2} ({3} distinct kmers)",
            [メッセージID.ゲノムサイズとカバレッジの推定] = "[Info] Estimated genome size: {0:N0} bp, estimated coverage: {1}",
            [メッセージID.k自動選択_リード長不明] = "[Info] Could not sample read length; keeping -k {0}",
            [メッセージID.k自動選択_リード長が短い] = "[Info] Observed read length ({0} bp) is too short for automatic k selection; keeping -k {1}",
            [メッセージID.k自動選択] = "[Info] Auto-selected k={0} based on observed read length ({1} bp); pass -k to override",
            [メッセージID.開始kmerの探索] = "[Debug] Searching for initial k-mer",
            [メッセージID.リード長の観測値] = "[Info] Observed read length (sampled median): {0} bp",
            [メッセージID.一時ディレクトリが既にある] = "Directory {0} already exists; choose another name for -t",
            [メッセージID.開発中] = "Under development",
            [メッセージID.リード読込の進捗] = "[Debug] Loaded {0} reads",
            [メッセージID.リード1の読込開始] = "Loading forward reads file",
            [メッセージID.単一リードの読込開始] = "Loading reads file",
            [メッセージID.Phred_ファイル間で不一致] = "[Warning] Discrepancy in Phred offset inference between read files (read1 -> {0}, read2 -> {1}); retaining -p {2}",
            [メッセージID.Phred_未確定] = "undetermined",
            [メッセージID.kmer種類数] = "[Debug] Distinct k-mers: {0}",
            [メッセージID.採用kmer数] = "[Debug] Retained k-mers: {0}",
            [メッセージID.門で落としたkmer数] = "[Debug] Singleton gate: {0} slots, {1} k-mers seen only once were not counted",
            [メッセージID.概要_説明] = "Tsugiki is a short-read genome assembler for viruses",
            [メッセージID.概要_バージョン] = "Version: {0}",
            [メッセージID.ヘルプ_使い方] = "Usage: tsugiki {0} <path> [{1} <path>] [options]",
            [メッセージID.ヘルプ節_入力] = "# Input",
            [メッセージID.ヘルプ節_kmerと品質] = "# k-mer / Quality",
            [メッセージID.ヘルプ節_出力とその他] = "# Output / Misc",
            [メッセージID.ヘルプ_リード1] = "Forward fastq(.gz) path (required; also used for single-end reads). Comma-separate to give several libraries",
            [メッセージID.ヘルプ_リード2] = "Reverse fastq(.gz) path. Comma-separate in the same order as -1",
            [メッセージID.ヘルプ_シングル] = "Single-end fastq(.gz) path. Comma-separate to give several libraries; they are added to the -1/-2 libraries",
            [メッセージID.ヘルプ_長リード] = "Nanopore (R10.4.1) fastq(.gz) path. Assembles from the long reads, for one isolated phage; with -1/-2/-s reads of the same sample, their bases are used to correct the result",
            [メッセージID.ヘルプ_プライマー] = "Primer sequences of a tiled amplicon scheme (FASTA, or BED/TSV with a sequence column), used with -ont: the reads are assembled amplicon by amplicon, joined at their overlaps and cut where no insert was read; primer bases are not used",
            [メッセージID.ヘルプ_k長] = "k-mer length, an odd number shorter than the reads (default: auto-selected from read length, capped at {0})",
            [メッセージID.ヘルプ_kmerカットオフ] = "Minimum trusted k-mer count (default: auto-selected from k-mer spectrum)",
            [メッセージID.ヘルプ_Phred] = "Phred score ASCII offset ({0}) (default: {1})",
            [メッセージID.ヘルプ_クオリティカットオフ] = "Minimum trusted base quality score (default: {0})",
            [メッセージID.ヘルプ_メモリ予算] = "Memory limit for k-mer counting, e.g. 2G, 512M (default: 1/4 of available memory, 768M to 4G; {0} here)",
            [メッセージID.ヘルプ_メモリ上限] = "Upper limit of managed memory (the GC heap) for the whole run, e.g. 16G; the process uses a little more for native buffers. Without -mem, the k-mer counting budget becomes 1/4 of this limit (768M to 4G). A run that needs more stops with an out-of-memory error (default: no limit)",
            [メッセージID.メモリ上限を掛けた] = "[Info] Limited the GC heap to {0} (-maxmem)",
            [メッセージID.メモリ上限を掛けられなかった] = "[Warning] Could not limit the GC heap to {0} (-maxmem); the run continues without the limit",
            [メッセージID.メモリ上限で足りなかった] = "[Error] Ran out of memory under the limit -maxmem {0}; raise the limit or omit -maxmem",
            [メッセージID.開始できない] = "[Error] Cannot start: {0}",
            [メッセージID.ヘルプ_一時ディレクトリ] = "Working directory for final output and intermediate files (default: {0})",
            [メッセージID.ヘルプ_一時ディレクトリ削除] = "Delete intermediate files upon completion, keeping final output and logs (default: false)",
            [メッセージID.ヘルプ_スレッド数] = "Worker threads for read loading (default: logical processor count)",
            [メッセージID.ヘルプ_言語] = "Message language (default: {0})",
            [メッセージID.ヘルプ_バージョン] = "Display version information and exit",
            [メッセージID.ヘルプ_ヘルプ] = "Display usage information and exit",
            [メッセージID.ヘルプ_オンメモリ] = "Keep intermediate reads and k-mer counting runs in memory instead of on disk; uses more memory, cannot be combined with -mem (default: false)",
            [メッセージID.分岐のない閉路] = "[Info] Recovered {0} unbranched closed loop(s) missed by standard entry criteria",
            [メッセージID.ヘルプ_間引き深さ] = "When the k-mer depth is far above this value, thin the reads so that each region keeps about this depth; 0 turns thinning off (default: {0})",
            [メッセージID.深さを間引いた] = "[Info] Estimated k-mer depth {0}x is far above {1}x, so reads were thinned: kept {2:N0} of {3:N0} read(s) or pair(s)",
            [メッセージID.kmerカットオフ_誤りが少ない] = "[Info] Only {0:N0} k-mer(s) appear once (under {1}% of the estimated genome size), so there is no error population to cut away; the k-mer cutoff is lowered to {2}",
            [メッセージID.環状と判定] = "[Info] {0} contig(s) close into a circle with no pile-up of read starts at fixed ends; written as circular",
            [メッセージID.末端反復と判定] = "[Info] Contig {0} closes into a circle, but read starts pile up at both ends of a {1} bp stretch; written as a linear genome with a {1} bp direct terminal repeat",
            [メッセージID.末端で切った] = "[Info] Contig {0} closes into a circle, but read starts pile up at one point from both sides; written as a linear genome cut there",
            [メッセージID.環の判定保留] = "[Info] Contig {0} closes into a circle, but the pile-ups of read starts do not fit a terminal repeat; written as one turn without calling it circular",
            [メッセージID.八の字を分けた] = "[Info] A {0} bp unitig joins two loops ({1} bp and {2} bp) like a figure eight; wrote each loop with the joining unitig attached (two separate circles, one circle holding the joining sequence twice, and a tandem repeat all fit, so neither is called circular)",
            [メッセージID.先端を刈った] = "[Info] Clipped {0} short dead-end branch(es) left by read errors in {1} round(s); kept {2} that differ from the main path in sequence",
            [メッセージID.泡を潰した] = "[Info] Collapsed a bubble judged to be a read error ({0}): kept the {1} bp path (depth {3}), removed the {2} bp path (depth {4})",
            [メッセージID.折り返しを刈った] = "[Info] Clipped a fold-back branch (a dead end that turns into the reverse complement of nearby sequence, an artefact of library preparation): {0} bp past the branch point, depth {1} against {2} on the main path",
            [メッセージID.折り返しの数] = "[Info] Clipped {0} fold-back branch(es); the count is written as foldback_tips in the headers",
            [メッセージID.少数派を別に残した] = "[Info] Kept a minor variant ({0}, {5:F1}%): the {1} bp majority path (depth {3}) runs through, and the {2} bp minority path (depth {4}) is written as its own record (variant=minor)",
            [メッセージID.変異の泡を切った] = "[Info] Kept a variant bubble cut as it is ({0}, minority {5:F1}%): the {1} bp path (depth {3}) and the {2} bp path (depth {4}) are both written (variant=branch)",
            [メッセージID.少数派の下限] = "[Info] Minor variants can be kept from about {0:F1}% of the reads where the depth is typical (k-mer cutoff {1} against an assembly depth of about {2:F0}x; never below {3:F0}%); rarer ones cannot be told from read errors and are lost",
            [メッセージID.少数派の下限_拾い直す] = "[Info] Minor variants form bubbles from about {0:F1}% of the reads where the depth is typical (k-mer cutoff {1} against an assembly depth of about {2:F0}x); rarer ones (never below {3:F0}%) are re-checked against the original reads and kept as rescued=true records when they pass",
            [メッセージID.少数側を拾い直した] = "[Info] Re-checked minor paths that fell below the k-mer cutoff against the original reads: {0} candidates, {1} kept as minor variants (rescued=true)",
            [メッセージID.少数派の断片を移した] = "[Info] Set aside {0} long dead-end branches and {1} unconnected pieces that copy the main path with a few differences at a low share of the reads (parts of a minority strain that only partly passed the k-mer cutoff); the minority paths are re-checked against the original reads",
            [メッセージID.控えkmer数] = "[Debug] k-mers kept aside below the cutoff (seen {1} times or more): {0}",
            [メッセージID.控えを絞った] = "[Info] Too many k-mers below the cutoff to keep aside; only those seen {0} times or more are kept (cutoff {1}), so rarer minor variants are not re-checked",
            [メッセージID.深さの隙間を埋めた] = "[Info] Filled a low-depth gap of {0} bp between two dead ends with k-mers below the cutoff (minimum depth in the original reads: {1:F0}); the count is written as filled in the headers",
            [メッセージID.渡りの枝を刈った] = "[Info] Clipped a dead-end branch whose far end copies another part of the assembly (a subgenomic RNA junction or a PCR chimera): {0} bp past the branch point, depth {1:F0} against {2:F0} on the main path; the count is written as junction_tips in the headers",
            [メッセージID.リードで繋いだ] = "[Info] Joined two contig ends with {0} reads that contain unique sequence on both sides ({1} bp between the ends, negative if they overlap); {2:F0}% of the reads agree on this length; the count is written as spanned in the headers",
            [メッセージID.アダプターの読み抜け] = "[Warning] {1:F0}% of sampled reads in {0} contain {2} adapter sequence (insert shorter than the read). Tsugiki trims adapters only in paired-end libraries and not with -at off; trim them before assembling, or most of the genome may not assemble",
            [メッセージID.継ぎ目に枝があり保留] = "[Info] Contig {0} closes into a circle, but a short dead-end branch hangs at the seam and read starts do not pile up at fixed ends (the library may not keep molecule ends); written as one turn without calling it circular",
            [メッセージID.端の消えるライブラリで保留] = "[Info] Contig {0} closes into a circle with no pile-up of read starts, but the library does not keep molecule ends (Tn5), so this is no evidence for a circle (a linear genome with a long terminal repeat looks the same); written as one turn without calling it circular",
            [メッセージID.Tn5のライブラリ] = "[Info] The library looks like a Tn5 (Nextera) library (start-of-read bias {0:F2}); molecule ends are not kept, so a circle without pile-ups is not called circular",
            [メッセージID.ヘルプ_アダプター切り] = "Trim adapters in paired-end libraries: {0} trims a library when at least {3}% of sampled reads contain a known adapter, {1} always trims, {2} never trims (default: {0}). A read is cut only where the adapter position is confirmed by the overlap with its mate. {2} also turns off trimming of poly-G tails",
            [メッセージID.ヘルプ_アンプリコン] = "Treat the data as tiled amplicons (e.g. ARTIC): {0} does so when at least {3:F0}% of sampled reads start at a few hundred fixed positions (whole amplicons read from the primers), {1} always (use it for amplicons fragmented before sequencing, such as COVIDSeq or Nextera), {2} never (default: {0}). Overlapping read pairs are merged and dead ends that overlap by at least 30 bp at amplicon junctions are joined",
            [メッセージID.ヘルプ_変異の書き方] = "How to write minor variants (slightly different sequences seen on both strands in at least {2:F0}% of the reads): {0} runs the majority through as one record and writes each minority path as a separate record pointing to it, {1} leaves the graph cut at each variant and marks both branches (default: {0})",
            [メッセージID.アダプターを切った] = "[Info] {0}: {1:F1}% of sampled reads contain {2} adapter; trimmed {3:N0} of {4:N0} pair(s) where the mate overlap confirms the adapter, dropped {5:N0} adapter-dimer pair(s) (trimmed length 10/50/90%: {6}/{7}/{8} bp)",
            [メッセージID.アダプターの切りが少ない] = "[Warning] {0}: {1:F1}% of sampled reads contain {2} adapter, but only {3:F1}% of pairs were trimmed; the adapter-like sequence may be part of the genome, or the mates may not overlap as expected",
            [メッセージID.重なる組を二重に数える] = "[Warning] {0}: with -q 0 the R2 of trimmed pairs cannot be left out of k-mer counting, so each overlapping pair is counted twice and the spectrum may be misread",
            [メッセージID.末端反復を深さで判定] = "[Info] Contig {0} closes into a circle with no pile-up of read starts, but a {1} bp stretch has about twice the depth; written as a linear genome with a {1} bp direct terminal repeat (ends come from depth and may sit slightly inside the true ends)",
            [メッセージID.混入の疑い] = "[Info] {0} sequence(s) are not joined to the main genome and are much shallower than it; marked contamination=suspected (host or vector, not removed)",
            [メッセージID.本体が最長でない] = "[Warn] The component with the most reads ({0} bp in total) is not the longest one; check whether the main genome was chosen correctly",
            [メッセージID.深い別成分] = "[Warn] Component {0} ({1} bp) is not joined to the main genome and is {2:F1}x as deep; it may be a vector, plasmid, satellite or defective genome",
            [メッセージID.混入の判定を見送った] = "[Info] The main genome component holds only {0} bp of the {1} bp in sequences of 200 bp or more (it may be fragmented, or the host may dominate), so only sequences far shallower than the main genome (relative depth below {2:F2}) were marked as contamination",
            [メッセージID.本体グループ] = "[Info] Grouped {0} unconnected components of similar depth as the main genome ({1:N0} bp in total, depth {2:F2}-{3:F2} of the seed). This may be a segmented genome; the number of components need not equal the number of segments",
            [メッセージID.本体グループが多すぎる] = "[Info] Too many components ({0}, {1:N0} bp) have a depth close to the main genome (likely host); kept the main genome as a single component",
            [メッセージID.背景から本体を移した] = "[Info] Found a cell-sized background ({0} components, {1:N0} bp, likely host) and moved the main genome to the deeper minority ({2:F1}x as deep)",
            [メッセージID.背景だけ] = "[Warn] Found a cell-sized background ({0} components, {1:N0} bp) and no deeper minority; the sample may be host only, or a giant virus",
            [メッセージID.ヘルプ_ログ水準] = "Console log verbosity level (default: {0}); full log is always saved to {1} in temp directory",
        };

        /// <summary>
        /// 日本語
        /// </summary>
        private static readonly Dictionary<メッセージID, string> C_辞書_日本語 = new()
        {
            [メッセージID.Unitigを書き出した] = "[Info] unitig を {0} 本 {1} に書き出した",
            [メッセージID.kmerインデックス構築開始] = "k-mer インデックスの構築を開始",
            [メッセージID.kmerカットオフ適用] = "k-mer カットオフを適用中",
            [メッセージID.Unitig構築開始] = "unitig の構築を開始",
            [メッセージID.リード読込完了] = "{1} から {0} 件のリードを読み込み完了",
            [メッセージID.リード2の読込開始] = "リバースリードファイルを読み込み中",
            [メッセージID.例外を無視_見出し] = "[Warning] 以下の例外を無視して処理を続行します:",
            [メッセージID.例外を無視_メソッド] = "          メソッド: {0}",
            [メッセージID.停止_見出し] = "[Error] 処理が停止しました:",
            [メッセージID.停止_メソッド] = "        メソッド: {0}",
            [メッセージID.タイムスタンプ] = "[Log] {0:yyyy/MM/dd HH:mm:ss}",
            [メッセージID.Phred_明示指定と不一致] = "[Warning] クオリティ形式が Phred{0} に見えますが -p {1} が指定されています。明示指定を優先しますが、データが実際に Phred{3} の場合は -p {2} で再実行してください",
            [メッセージID.Phred_自動判定] = "[Info] Phred オフセットを {0} と自動判定 (検出 ASCII 範囲: [{1}, {2}]) -- 上書きする場合は -p を指定してください",
            [メッセージID.Phred_検査の警告] = "[Warning] {0} の Phred エンコーディング検査警告: {1}",
            [メッセージID.kmerカットオフ_混合モデル] = "[Info] k-mer カットオフを {0} に自動決定 (2 成分混合モデルの切れ目: {5}、単一コピー平均: {1:0.#}、信頼下限: {2}、過分散: {3:0.##}、EM 反復: {4} 回) -- 上書きする場合は -kc を指定してください",
            [メッセージID.kmerカットオフ_谷が不明] = "[Info] ヒストグラムの明確な谷を検出不可 (二峰性スペクトルの欠如) -- -kc {0} を保持",
            [メッセージID.kmerカットオフ_スペクトル] = "[Info] k-mer スペクトルより k-mer カットオフを {0} に自動決定 -- 上書きする場合は -kc を指定してください",
            [メッセージID.kmerヒストグラム] = "[Info] k-mer 出現頻度ヒストグラム (出現回数: 固有 k-mer 数): {0}",
            [メッセージID.スペクトルの谷が不明] = "[Info] ヒストグラムの明確な谷を検出できませんでした (現在のカバレッジでは二峰性を示さない可能性があります)",
            [メッセージID.スペクトルの谷とピーク] = "[Info] k-mer スペクトル: 谷 = 頻度 {0} ({1} 種類)、単一コピーピーク = 頻度 {2} ({3} 種類)",
            [メッセージID.ゲノムサイズとカバレッジの推定] = "[Info] 推定ゲノムサイズ: {0:N0} bp、推定カバレッジ: {1}",
            [メッセージID.k自動選択_リード長不明] = "[Info] リード長をサンプル抽出できなかったため -k {0} を保持",
            [メッセージID.k自動選択_リード長が短い] = "[Info] 観測リード長 ({0} bp) が自動選択には短すぎるため -k {1} を保持",
            [メッセージID.k自動選択] = "[Info] 観測リード長 ({1} bp) に基づき k={0} を自動選択 -- 上書きする場合は -k を指定してください",
            [メッセージID.開始kmerの探索] = "[Debug] 開始 k-mer を探索中",
            [メッセージID.リード長の観測値] = "[Info] 観測リード長 (サンプル中央値): {0} bp",
            [メッセージID.一時ディレクトリが既にある] = "ディレクトリ {0} は既に存在します。-t に別の名前を指定してください",
            [メッセージID.開発中] = "開発中機能です",
            [メッセージID.リード読込の進捗] = "[Debug] {0} 件のリードを読み込み完了",
            [メッセージID.リード1の読込開始] = "フォワードリードファイルを読み込み中",
            [メッセージID.単一リードの読込開始] = "リードファイルを読み込み中",
            [メッセージID.Phred_ファイル間で不一致] = "[Warning] 2 つのリードファイル間で Phred オフセット推定値が不一致です (read1 -> {0}、read2 -> {1}) -- 指定値 -p {2} を維持します",
            [メッセージID.Phred_未確定] = "未確定",
            [メッセージID.kmer種類数] = "[Debug] 固有 k-mer 数: {0}",
            [メッセージID.採用kmer数] = "[Debug] 採用 k-mer 数: {0}",
            [メッセージID.門で落としたkmer数] = "[Debug] 1 回の門: 位置 {0}、1 回しか出ない k-mer {1} 件を数えの表に入れなかった",
            [メッセージID.概要_説明] = "Tsugiki -- ウイルス向けショートリードゲノムアセンブラ",
            [メッセージID.概要_バージョン] = "バージョン: {0}",
            [メッセージID.ヘルプ_使い方] = "使用方法: tsugiki {0} <path> [{1} <path>] [options]",
            [メッセージID.ヘルプ節_入力] = "# 入力設定",
            [メッセージID.ヘルプ節_kmerと品質] = "# k-mer / 品質設定",
            [メッセージID.ヘルプ節_出力とその他] = "# 出力 / その他設定",
            [メッセージID.ヘルプ_リード1] = "フォワード側 fastq(.gz) のパス (必須。シングルエンド時も指定)。カンマ区切りで複数ライブラリを渡せる",
            [メッセージID.ヘルプ_リード2] = "リバース側 fastq(.gz) のパス。-1 と同じ順でカンマ区切り",
            [メッセージID.ヘルプ_シングル] = "シングルエンド fastq(.gz) のパス。カンマ区切りで複数指定でき、-1/-2 のライブラリに加わる",
            [メッセージID.ヘルプ_長リード] = "Nanopore (R10.4.1) の fastq(.gz) のパス。長いリードで組み立てる (単離ファージ 1 種が対象)。同じ試料の短いリードを -1/-2/-s で渡すと、塩基を直すのに使う",
            [メッセージID.ヘルプ_プライマー] = "タイル状のアンプリコンのプライマーの配列 (FASTA か、配列の列を持つ BED / TSV)。-ont と併せて使う。アンプリコンごとに配列を作って端の重なりで繋ぎ、挿入を読んだリードがない所では切る。プライマーの塩基は使わない",
            [メッセージID.ヘルプ_k長] = "k-mer 長 (奇数、リード長より短く) (デフォルト: リード長から自動算出、上限 {0})",
            [メッセージID.ヘルプ_kmerカットオフ] = "信頼する最小 k-mer 出現頻度 (デフォルト: k-mer スペクトルから自動算出)",
            [メッセージID.ヘルプ_Phred] = "Phred スコア ASCII オフセット ({0}) (デフォルト: {1})",
            [メッセージID.ヘルプ_クオリティカットオフ] = "信頼する塩基クオリティの下限値 (デフォルト: {0})",
            [メッセージID.ヘルプ_メモリ予算] = "k-mer カウント用のメモリ割り当て上限 (例: 2G, 512M) (デフォルト: 使えるメモリの 1/4 を 768M〜4G に収めた値、この環境では {0})",
            [メッセージID.ヘルプ_メモリ上限] = "実行全体のマネージドメモリ (GC のヒープ) の上限 (例: 16G)。プロセスはネイティブのバッファの分だけ少し多く使う。-mem を指定しないときは、k-mer カウント用の割り当てをこの上限の 1/4 (768M〜4G) にする。これより多く要る実行はメモリ不足で止まる (デフォルト: 上限なし)",
            [メッセージID.メモリ上限を掛けた] = "[Info] GC のヒープの上限を {0} にした (-maxmem)",
            [メッセージID.メモリ上限を掛けられなかった] = "[Warning] GC のヒープの上限を {0} にできなかった (-maxmem)。上限なしで続ける",
            [メッセージID.メモリ上限で足りなかった] = "[Error] 上限 -maxmem {0} の下でメモリが足りなくなった。上限を上げるか、-maxmem を外して流し直す",
            [メッセージID.開始できない] = "[Error] 実行を始められません: {0}",
            [メッセージID.ヘルプ_一時ディレクトリ] = "作業ディレクトリ。最終成果物と中間ファイルを出力 (デフォルト: {0})",
            [メッセージID.ヘルプ_一時ディレクトリ削除] = "終了時に中間ファイルを削除し、最終成果物とログのみ保持 (デフォルト: 削除しない)",
            [メッセージID.ヘルプ_スレッド数] = "リード読み込みに使用するワーカー スレッド数 (デフォルト: 論理プロセッサ数)",
            [メッセージID.ヘルプ_言語] = "表示メッセージの言語設定 (デフォルト: {0})",
            [メッセージID.ヘルプ_バージョン] = "バージョン情報を表示して終了",
            [メッセージID.ヘルプ_ヘルプ] = "ヘルプメッセージを表示して終了",
            [メッセージID.ヘルプ_オンメモリ] = "中間のリードと k-mer 計数の途中結果をディスクではなくメモリに置く。メモリ使用量は増える。-mem とは併用できない (デフォルト: false)",
            [メッセージID.分岐のない閉路] = "[Info] 通常のエントリ条件で取得できない分岐のない閉路 {0} 個を回収",
            [メッセージID.ヘルプ_間引き深さ] = "k-mer の深さがこの値を大きく超えるとき、どの領域もおよそこの深さになるようにリードを間引く。0 で間引かない (デフォルト: {0})",
            [メッセージID.深さを間引いた] = "[Info] 推定 k-mer 深さ {0}x が {1}x を大きく超えるため、リードを間引いた: {3:N0} 本 (組) のうち {2:N0} 本 (組) を残した",
            [メッセージID.kmerカットオフ_誤りが少ない] = "[Info] 1 回しか出ない k-mer が {0:N0} 種類 (推定ゲノムサイズの {1}% 未満) と少なく、切り分ける誤りの群れがないため、k-mer カットオフを {2} に下げた",
            [メッセージID.環状と判定] = "[Info] 環に閉じ、決まった端にリードの始まりが積み上がらない contig を {0} 本、環状として書き出した",
            [メッセージID.末端反復と判定] = "[Info] contig {0} は環に閉じるが、{1} bp の区間の両端にリードの始まりが積み上がるため、{1} bp の末端反復を持つ線状ゲノムとして書き出した",
            [メッセージID.末端で切った] = "[Info] contig {0} は環に閉じるが、一点の両側からリードの始まりが積み上がるため、そこで切った線状ゲノムとして書き出した",
            [メッセージID.環の判定保留] = "[Info] contig {0} は環に閉じるが、リードの始まりの積み上がりが末端反復の形に合わないため、環状とは書かずに 1 周ぶんを書き出した",
            [メッセージID.八の字を分けた] = "[Info] {0} bp の unitig が 2 つの輪 ({1} bp と {2} bp) を 8 の字に繋いでいたため、輪ごとに繋ぎの配列を付けて書き出した (別々の 2 つの環、繋ぎを 2 か所に持つ 1 つの環、繰り返しのどれとも合うため、環状とは書かない)",
            [メッセージID.先端を刈った] = "[Info] 読み誤りが作る短い行き止まりの枝を {0} 本刈った ({1} 回)。配列が本道と違うため残した枝: {2} 本",
            [メッセージID.泡を潰した] = "[Info] 読み誤りとみられる泡を潰した ({0}): {1} bp の道 (深さ {3}) を残し、{2} bp の道 (深さ {4}) を消した",
            [メッセージID.折り返しを刈った] = "[Info] 折り返しの枝 (近くの配列の逆向きの写しへ折り返して行き止まる、ライブラリを作るときの癖) を刈った: 分岐点から先 {0} bp、深さ {1} (本道 {2})",
            [メッセージID.折り返しの数] = "[Info] 折り返しの枝を {0} 本刈った (見出しの foldback_tips に数を書く)",
            [メッセージID.少数派を別に残した] = "[Info] 少数派の違いを残した ({0}、割合 {5:F1}%): {1} bp の多数側 (深さ {3}) を通しで繋ぎ、{2} bp の少数側 (深さ {4}) は別の配列 (variant=minor) に書く",
            [メッセージID.変異の泡を切った] = "[Info] 本物の違いとみた泡を切ったまま残した ({0}、少数側 {5:F1}%): {1} bp の道 (深さ {3}) と {2} bp の道 (深さ {4}) をどちらも書く (variant=branch)",
            [メッセージID.少数派の下限] = "[Info] 少数派の違いを拾えるのは、深さが中ほどの所で割合がおよそ {0:F1}% 以上のもの (k-mer のカットオフ {1}、組み上げに使った深さ約 {2:F0} 倍。深くても {3:F0}% 未満は拾わない)。それより少ない違いは読み誤りと見分けられず消える",
            [メッセージID.少数派の下限_拾い直す] = "[Info] 少数派の違いが泡になるのは、深さが中ほどの所で割合がおよそ {0:F1}% 以上のもの (k-mer のカットオフ {1}、組み上げに使った深さ約 {2:F0} 倍)。それより少ない違い ({3:F0}% 未満は拾わない) は元のリードで確かめて拾い直し、通ったものを rescued=true の配列に書く",
            [メッセージID.少数側を拾い直した] = "[Info] カットオフ未満で落ちた少数側の道を元のリードで確かめて拾い直した: 候補 {0} 本のうち {1} 本を少数側として残す (rescued=true)",
            [メッセージID.少数派の断片を移した] = "[Info] 本道の写しで違いが少しだけあり、リードの割合の小さい長い行き止まりの枝 {0} 本と、どこにも繋がらない小片 {1} 本を控えへ移した (少数派の株の k-mer が所々だけカットオフを越えてできたもの)。少数側の道は元のリードで確かめて拾い直す",
            [メッセージID.控えkmer数] = "[Debug] カットオフ未満で控えた k-mer 数 ({1} 回以上): {0}",
            [メッセージID.控えを絞った] = "[Info] カットオフ未満の k-mer が多いので、{0} 回以上出たものだけ控える (カットオフ {1})。それより少ない少数派の違いは拾い直さない",
            [メッセージID.深さの隙間を埋めた] = "[Info] 深さがカットオフに届かない隙間 {0} bp を、行き止まりの間の浅い k-mer で埋めた (元のリードでの最小の深さ {1:F0}。見出しの filled に数を書く)",
            [メッセージID.渡りの枝を刈った] = "[Info] 先が別の所の写しの、行き止まりの枝を刈った (サブゲノム RNA の継ぎ目か PCR のキメラ): 分岐点から先 {0} bp、深さ {1:F0} (本道 {2:F0})。見出しの junction_tips に数を書く",
            [メッセージID.リードで繋いだ] = "[Info] 切れ目の両側の固有の配列を 1 本で含むリード {0} 本で繋いだ (端の間 {1} bp、負なら重なり)。この長さのリードは {2:F0}%。見出しの spanned に数を書く",
            [メッセージID.アダプターの読み抜け] = "[Warning] {0} の標本のリードの {1:F0}% に {2} のアダプターの配列がある (挿入断片がリードより短い)。Tsugiki がアダプターを切るのはペアエンドのライブラリだけで、-at off でも切らないので、先に切ってから組み立ててください (切らないと、ゲノムの大半が組めないことがある)",
            [メッセージID.継ぎ目に枝があり保留] = "[Info] contig {0} は環に閉じるが、継ぎ目に短い行き止まりの枝があり、決まった端へのリードの始まりの積み上がりもない (分子の端が残らない作り方のライブラリかもしれない) ため、環状とは書かずに 1 周ぶんを書き出した",
            [メッセージID.端の消えるライブラリで保留] = "[Info] contig {0} は環に閉じ、リードの始まりの積み上がりもないが、分子の端が残らない (Tn5 の) ライブラリなので環状の根拠にならない (長い末端反復を持つ線状のゲノムも同じに見える) ため、環状とは書かずに 1 周ぶんを書き出した",
            [メッセージID.Tn5のライブラリ] = "[Info] Tn5 (Nextera) で作ったライブラリとみられる (リードの先頭の癖 {0:F2})。分子の端が残らないので、積み上がりのない環は環状と書かない",
            [メッセージID.ヘルプ_アダプター切り] = "ペアエンドのライブラリのアダプターを切る。{0} は標本のリードの {3}% 以上が既知のアダプターを含むライブラリだけ、{1} は常に、{2} は切らない (デフォルト: {0})。切るのは、アダプターの位置を相方のリードとの重なりで確かめられた所だけ。{2} では、リードの末尾に並ぶ G も切らない",
            [メッセージID.ヘルプ_アンプリコン] = "タイル状のアンプリコン (ARTIC など) のデータとして扱う。{0} は標本のリードの {3:F0}% 以上が数百か所の決まった位置から始まる (プライマーからアンプリコンを丸ごと読んだ) ときだけ、{1} は常に (COVIDSeq や Nextera のように断片化してから読んだアンプリコンで使う)、{2} は扱わない (デフォルト: {0})。重なる対を 1 本に繋ぎ、アンプリコンの継ぎ目で 30 塩基以上重なる行き止まりどうしを繋ぐ",
            [メッセージID.ヘルプ_変異の書き方] = "少数派の違い (リードの {2:F0}% 以上に両鎖で出る、少し違う配列) の書き方。{0} は多数側を通しで 1 本にし、少数側をそれを指す別の配列に書く。{1} は違いの所で切ったまま、両方の枝に印を付ける (デフォルト: {0})",
            [メッセージID.アダプターを切った] = "[Info] {0}: 標本のリードの {1:F1}% が {2} のアダプターを含むため切った。相方との重なりでアダプターを確かめた {3:N0} 組を切り ({4:N0} 組のうち)、アダプター二量体の {5:N0} 組を捨てた (切った長さの 10/50/90%: {6}/{7}/{8} bp)",
            [メッセージID.アダプターの切りが少ない] = "[Warning] {0}: 標本のリードの {1:F1}% が {2} のアダプターを含むのに、切れた組は {3:F1}% だけだった。アダプターに似た配列がゲノムにあるか、相方との重なりが想定どおりでない",
            [メッセージID.重なる組を二重に数える] = "[Warning] {0}: -q 0 では、アダプターを切った組の R2 を k-mer の数えから外せないため、重なる組を 2 回ずつ数える (スペクトルを読み違えることがある)",
            [メッセージID.末端反復を深さで判定] = "[Info] contig {0} は環に閉じ、リードの始まりの積み上がりもないが、{1} bp の区間の深さが約 2 倍のため、{1} bp の末端反復を持つ線状ゲノムとして書き出した (端は深さから決めたので、真の端より少し内側にずれうる)",
            [メッセージID.混入の疑い] = "[Info] 本体と繋がらず、本体よりずっと浅い配列 {0} 本に contamination=suspected の印を付けた (宿主やベクター由来の疑い、捨ててはいない)",
            [メッセージID.本体が最長でない] = "[Warn] リードの最も多い成分 (総長 {0} bp) が最も長い成分ではない。本体の選び方が正しいか確かめてください",
            [メッセージID.深い別成分] = "[Warn] 成分 {0} ({1} bp) は本体と繋がらず、深さが本体の {2:F1} 倍ある。ベクター、プラスミド、サテライト、欠損ゲノムの可能性がある",
            [メッセージID.混入の判定を見送った] = "[Info] 本体の成分が、200 bp 以上の配列の総長 {1} bp のうち {0} bp しかない (本体が断片に切れているか、宿主が多い) ため、本体より極端に浅い (相対深さ {2:F2} 未満の) 配列にだけ混入の印を付けた",
            [メッセージID.本体グループ] = "[Info] 本体と深さの近い、繋がらない成分 {0} 個を本体グループにまとめた (合計 {1:N0} bp、深さは種の {2:F2}-{3:F2} 倍)。分節ゲノムかもしれない (成分の数は分節の数と一致しないことがある)",
            [メッセージID.本体グループが多すぎる] = "[Info] 本体と深さの近い成分が多すぎる ({0} 個、{1:N0} bp、宿主らしい) ため、本体は 1 つの成分のままにした",
            [メッセージID.背景から本体を移した] = "[Info] 細胞の大きさの背景 ({0} 成分、{1:N0} bp、宿主らしい) があり、より深い少数派 ({2:F1} 倍) を本体にした",
            [メッセージID.背景だけ] = "[Warn] 細胞の大きさの背景 ({0} 成分、{1:N0} bp) があり、より深い少数派がない。宿主だけの試料か、巨大ウイルスかもしれない",
            [メッセージID.ヘルプ_ログ水準] = "コンソールへのログ出力詳細度 (デフォルト: {0})。一時ディレクトリの {1} には常時全ログを保存",
        };

        /// <summary>
        /// 中国語
        /// </summary>
        private static readonly Dictionary<メッセージID, string> C_辞書_中国語 = new()
        {
            [メッセージID.Unitigを書き出した] = "[Info] 已将 {0} 条 unitig 写入 {1}",
            [メッセージID.kmerインデックス構築開始] = "开始构建 k-mer 索引",
            [メッセージID.kmerカットオフ適用] = "正在应用 k-mer 截断阈值",
            [メッセージID.Unitig構築開始] = "开始构建 unitig",
            [メッセージID.リード読込完了] = "已从 {1} 读取 {0} 条 reads",
            [メッセージID.リード2の読込開始] = "正在读取反向 reads 文件",
            [メッセージID.例外を無視_見出し] = "[Warning] 将忽略以下异常并继续运行：",
            [メッセージID.例外を無視_メソッド] = "          方法：{0}",
            [メッセージID.停止_見出し] = "[Error] 程序运行已停止：",
            [メッセージID.停止_メソッド] = "        方法：{0}",
            [メッセージID.タイムスタンプ] = "[Log] {0:yyyy/MM/dd HH:mm:ss}",
            [メッセージID.Phred_明示指定と不一致] = "[Warning] 质量格式看起来像 Phred{0}，但显式指定了 -p {1}；优先采用显式指定值 (若数据确为 Phred{3}，请使用 -p {2} 重新运行)",
            [メッセージID.Phred_自動判定] = "[Info] 根据质量字符串自动判定 Phred 偏移为 {0} (观测 ASCII 范围：[{1}, {2}])；显式指定 -p 可覆盖此设置",
            [メッセージID.Phred_検査の警告] = "[Warning] {0} 的 Phred 编码检查警告：{1}",
            [メッセージID.kmerカットオフ_混合モデル] = "[Info] 自动选择 k-mer 截断阈值为 {0} (双成分混合模型的切分点：{5}，单拷贝均值：{1:0.#}，可信下限：{2}，离散度：{3:0.##}，EM 迭代：{4} 次)；显式指定 -kc 可覆盖",
            [メッセージID.kmerカットオフ_谷が不明] = "[Info] 无法识别明确的直方图谷值 (可能缺乏双峰特征)，保持 -kc {0}",
            [メッセージID.kmerカットオフ_スペクトル] = "[Info] 根据 k-mer 谱自动选择 k-mer 截断阈值为 {0}；显式指定 -kc 可覆盖",
            [メッセージID.kmerヒストグラム] = "[Info] k-mer 频数直方图 (出现次数: 独特 k-mer 数)：{0}",
            [メッセージID.スペクトルの谷が不明] = "[Info] 无法识别明确的直方图谷值 (在此覆盖度下 k-mer 谱可能不呈现双峰)",
            [メッセージID.スペクトルの谷とピーク] = "[Info] k-mer 谱：谷值位于频数 {0} ({1} 种)，单拷贝峰值位于频数 {2} ({3} 种)",
            [メッセージID.ゲノムサイズとカバレッジの推定] = "[Info] 估计基因组大小：{0:N0} bp，估计覆盖度：{1}",
            [メッセージID.k自動選択_リード長不明] = "[Info] 无法采样获得 read 长度，保持 -k {0}",
            [メッセージID.k自動選択_リード長が短い] = "[Info] 观测 read 长度 ({0} bp) 过短，无法自动选择 k，保持 -k {1}",
            [メッセージID.k自動選択] = "[Info] 根据观测 read 长度 ({1} bp) 自动选择 k={0}；显式指定 -k 可覆盖",
            [メッセージID.開始kmerの探索] = "[Debug] 正在搜索起始 k-mer",
            [メッセージID.リード長の観測値] = "[Info] 观测 read 长度 (采样中位数)：{0} bp",
            [メッセージID.一時ディレクトリが既にある] = "目录 {0} 已存在，请用 -t 指定其他名称",
            [メッセージID.開発中] = "功能正在开发中",
            [メッセージID.リード読込の進捗] = "[Debug] 已读取 {0} 条 reads",
            [メッセージID.リード1の読込開始] = "正在读取正向 reads 文件",
            [メッセージID.単一リードの読込開始] = "正在读取 reads 文件",
            [メッセージID.Phred_ファイル間で不一致] = "[Warning] 两个 reads 文件推断出的 Phred 偏移不一致 (read1 -> {0}，read2 -> {1})；保持 -p {2} 不变",
            [メッセージID.Phred_未確定] = "未确定",
            [メッセージID.kmer種類数] = "[Debug] 独特 k-mer 数：{0}",
            [メッセージID.採用kmer数] = "[Debug] 保留 k-mer 数：{0}",
            [メッセージID.門で落としたkmer数] = "[Debug] 单次门：位置 {0}，未计入仅出现一次的 k-mer {1} 个",
            [メッセージID.概要_説明] = "Tsugiki -- 面向病毒的短读长基因组组装工具",
            [メッセージID.概要_バージョン] = "版本：{0}",
            [メッセージID.ヘルプ_使い方] = "用法：tsugiki {0} <path> [{1} <path>] [options]",
            [メッセージID.ヘルプ節_入力] = "# 输入设置",
            [メッセージID.ヘルプ節_kmerと品質] = "# k-mer / 质量设置",
            [メッセージID.ヘルプ節_出力とその他] = "# 输出 / 其他设置",
            [メッセージID.ヘルプ_リード1] = "正向 fastq(.gz) 路径 (必填；单端 reads 也使用此项)。可用逗号分隔以指定多个文库",
            [メッセージID.ヘルプ_リード2] = "反向 fastq(.gz) 路径。按与 -1 相同的顺序用逗号分隔",
            [メッセージID.ヘルプ_シングル] = "单端 fastq(.gz) 路径。可用逗号分隔以指定多个文库，与 -1/-2 的文库合并",
            [メッセージID.ヘルプ_長リード] = "Nanopore (R10.4.1) 的 fastq(.gz) 路径。用长读段组装 (面向单一分离噬菌体)；若用 -1/-2/-s 给出同一样本的短读段，则用其校正碱基",
            [メッセージID.ヘルプ_プライマー] = "平铺扩增子方案的引物序列 (FASTA，或带序列列的 BED/TSV)，与 -ont 一起使用：逐个扩增子组装并按重叠连接，在没有读到插入片段处切开；不使用引物碱基",
            [メッセージID.ヘルプ_k長] = "k-mer 长度 (奇数，且短于 read 长度) (默认：根据 read 长度自动计算，上限 {0})",
            [メッセージID.ヘルプ_kmerカットオフ] = "可信 k-mer 的最小出现频数 (默认：根据 k-mer 谱自动计算)",
            [メッセージID.ヘルプ_Phred] = "Phred 分数 ASCII 偏移量 ({0}) (默认：{1})",
            [メッセージID.ヘルプ_クオリティカットオフ] = "可信碱基质量下限值 (默认：{0})",
            [メッセージID.ヘルプ_メモリ予算] = "k-mer 计数内存上限，如 2G、512M (默认：可用内存的 1/4，限制在 768M 到 4G 之间；本环境为 {0})",
            [メッセージID.ヘルプ_メモリ上限] = "整个运行的托管内存 (GC 堆) 上限，如 16G；进程还会为本机缓冲区多用一些。未指定 -mem 时，k-mer 计数内存为此上限的 1/4 (768M 到 4G)。需要更多内存的运行会因内存不足而停止 (默认：无上限)",
            [メッセージID.メモリ上限を掛けた] = "[Info] 已将 GC 堆上限设为 {0} (-maxmem)",
            [メッセージID.メモリ上限を掛けられなかった] = "[Warning] 无法将 GC 堆上限设为 {0} (-maxmem)，将在无上限的情况下继续",
            [メッセージID.メモリ上限で足りなかった] = "[Error] 在 -maxmem {0} 的上限下内存不足；请提高上限或去掉 -maxmem",
            [メッセージID.開始できない] = "[Error] 无法开始：{0}",
            [メッセージID.ヘルプ_一時ディレクトリ] = "工作目录，用于存放最终结果及中间文件 (默认：{0})",
            [メッセージID.ヘルプ_一時ディレクトリ削除] = "运行完成后删除中间文件，仅保留最终结果和日志 (默认：不删除)",
            [メッセージID.ヘルプ_スレッド数] = "用于读取 reads 的工作线程数 (默认：逻辑处理器数)",
            [メッセージID.ヘルプ_言語] = "消息显示语言 (默认：{0})",
            [メッセージID.ヘルプ_バージョン] = "显示版本信息并退出",
            [メッセージID.ヘルプ_ヘルプ] = "显示此帮助信息并退出",
            [メッセージID.ヘルプ_オンメモリ] = "将中间 reads 和 k-mer 计数的中间结果保存在内存而非磁盘中；内存用量会增加，不能与 -mem 同时使用 (默认：false)",
            [メッセージID.分岐のない閉路] = "[Info] 已找回常规入口条件未覆盖的无分支闭环 {0} 个",
            [メッセージID.ヘルプ_間引き深さ] = "当 k-mer 深度远超此值时，抽稀 reads，使各区域大致保留此深度；0 表示不抽稀 (默认：{0})",
            [メッセージID.深さを間引いた] = "[Info] 估计 k-mer 深度 {0}x 远超 {1}x，已抽稀 reads：{3:N0} 条 (对) 中保留 {2:N0} 条 (对)",
            [メッセージID.kmerカットオフ_誤りが少ない] = "[Info] 仅出现一次的 k-mer 只有 {0:N0} 种 (不到估计基因组大小的 {1}%)，没有需要切除的错误群体，因此将 k-mer 截断值降至 {2}",
            [メッセージID.環状と判定] = "[Info] {0} 条 contig 闭合成环，且 read 起点未在固定末端堆积；已按环状输出",
            [メッセージID.末端反復と判定] = "[Info] contig {0} 虽闭合成环，但 read 起点堆积在一段 {1} bp 区间的两端；已按带 {1} bp 末端正向重复的线状基因组输出",
            [メッセージID.末端で切った] = "[Info] contig {0} 虽闭合成环，但 read 起点从两侧堆积于同一点；已在该处切开，按线状基因组输出",
            [メッセージID.環の判定保留] = "[Info] contig {0} 虽闭合成环，但 read 起点的堆积不符合末端重复的形态；不标为环状，仅输出一周",
            [メッセージID.八の字を分けた] = "[Info] {0} bp 的 unitig 像数字 8 一样连接两个环 ({1} bp 和 {2} bp)；已为每个环附上连接序列分别输出 (两个独立的环、连接序列出现两次的单个环、串联重复均可解释，故不标为环状)",
            [メッセージID.先端を刈った] = "[Info] 已剪除读取错误产生的短末端分支 {0} 条 (共 {1} 轮)；因序列与主路径不同而保留 {2} 条",
            [メッセージID.泡を潰した] = "[Info] 已合并疑似读取错误的气泡 ({0}): 保留 {1} bp 路径 (深度 {3})，删除 {2} bp 路径 (深度 {4})",
            [メッセージID.折り返しを刈った] = "[Info] 已剪除折返分支 (折返到附近序列的反向互补后终止，建库产生的假象): 分支点后 {0} bp，深度 {1} (主路径 {2})",
            [メッセージID.折り返しの数] = "[Info] 共剪除折返分支 {0} 条 (数量写入标题的 foldback_tips)",
            [メッセージID.少数派を別に残した] = "[Info] 已保留少数变异 ({0}，比例 {5:F1}%): {1} bp 的多数路径 (深度 {3}) 连通输出，{2} bp 的少数路径 (深度 {4}) 作为单独序列输出 (variant=minor)",
            [メッセージID.変異の泡を切った] = "[Info] 判定为真实差异的气泡保持断开 ({0}，少数侧 {5:F1}%): {1} bp 路径 (深度 {3}) 与 {2} bp 路径 (深度 {4}) 均输出 (variant=branch)",
            [メッセージID.少数派の下限] = "[Info] 在深度适中的位置，可保留的少数变异比例约为 {0:F1}% 以上 (k-mer 截断值 {1}，组装深度约 {2:F0}x；最低 {3:F0}%)；更少的差异无法与读取错误区分而丢失",
            [メッセージID.少数派の下限_拾い直す] = "[Info] 在深度适中的位置，比例约 {0:F1}% 以上的少数变异会形成气泡 (k-mer 截断值 {1}，组装深度约 {2:F0}x)；更少的差异 (低于 {3:F0}% 不保留) 用原始读段核对后重新拾回，通过者输出为 rescued=true 序列",
            [メッセージID.少数側を拾い直した] = "[Info] 已用原始读段核对低于 k-mer 截断值而丢失的少数路径并重新拾回: 候选 {0} 条，其中 {1} 条作为少数变异保留 (rescued=true)",
            [メッセージID.少数派の断片を移した] = "[Info] 已将 {0} 条长的死端分支和 {1} 个不相连的小片段移入暂存 (它们是主路径的拷贝，仅有少量差异且读段比例很低，为少数株 k-mer 部分超过截断值所致)；少数路径将用原始读段核对后重新拾回",
            [メッセージID.控えkmer数] = "[Debug] 低于截断值而暂存的 k-mer 数 ({1} 次以上)：{0}",
            [メッセージID.控えを絞った] = "[Info] 低于截断值的 k-mer 过多，仅暂存出现 {0} 次以上者 (截断值 {1})；更少的少数变异不再重新核对",
            [メッセージID.深さの隙間を埋めた] = "[Info] 已用低于截断值的 k-mer 填补两个断头之间深度不足的间隙 {0} bp (原始读段中的最小深度 {1:F0}，数量写入标题的 filled)",
            [メッセージID.渡りの枝を刈った] = "[Info] 已剪除末端为组装中另一处拷贝的断头分支 (亚基因组 RNA 接合处或 PCR 嵌合体)：分支点后 {0} bp，深度 {1:F0} (主路径 {2:F0})，数量写入标题的 junction_tips",
            [メッセージID.リードで繋いだ] = "[Info] 已用 {0} 条同时包含断点两侧唯一序列的读段连接 (两端间隔 {1} bp，负值表示重叠)；{2:F0}% 的读段支持该长度，数量写入标题的 spanned",
            [メッセージID.アダプターの読み抜け] = "[Warning] {0} 的抽样读段中有 {1:F0}% 含有 {2} 接头序列 (插入片段短于读长)。Tsugiki 只对双端文库去除接头，使用 -at off 时也不去除，请先去除后再组装 (否则基因组的大部分可能无法组装)",
            [メッセージID.継ぎ目に枝があり保留] = "[Info] contig {0} 虽闭合成环，但接缝处挂有短的末端分支，且 read 起点未在固定末端堆积 (文库可能未保留分子末端)；不标为环状，仅输出一周",
            [メッセージID.端の消えるライブラリで保留] = "[Info] contig {0} 闭合成环且无 read 起点堆积，但文库不保留分子末端 (Tn5)，这不能作为环状的依据 (带长末端重复的线状基因组看起来相同)；不标为环状，仅输出一周",
            [メッセージID.Tn5のライブラリ] = "[Info] 文库疑似由 Tn5 (Nextera) 构建 (读段起始偏好 {0:F2})；分子末端不保留，无堆积的环不标为环状",
            [メッセージID.ヘルプ_アダプター切り] = "去除双端文库的接头：{0} 仅在抽样读段中至少 {3}% 含有已知接头时去除，{1} 总是去除，{2} 不去除 (默认：{0})。只在接头位置经配对读段的重叠确认处切除。{2} 时也不切除读段末尾连续的 G",
            [メッセージID.ヘルプ_アンプリコン] = "按平铺扩增子 (如 ARTIC) 数据处理：{0} 仅在抽样读段中至少 {3:F0}% 从数百个固定位置开始时 (从引物读取完整扩增子)，{1} 总是 (用于测序前已片段化的扩增子，如 COVIDSeq 或 Nextera)，{2} 不处理 (默认：{0})。合并重叠的读段对，并在扩增子接合处连接重叠至少 30 bp 的末端",
            [メッセージID.ヘルプ_変異の書き方] = "少数变异 (在至少 {2:F0}% 的读段中双链均出现的略有不同的序列) 的输出方式：{0} 将多数路径连通为一条，并将少数路径作为指向它的单独序列输出；{1} 在差异处保持断开并标记两条分支 (默认：{0})",
            [メッセージID.アダプターを切った] = "[Info] {0}：抽样读段中有 {1:F1}% 含有 {2} 接头，已去除。经配对重叠确认接头的 {3:N0} 对被切除 ({4:N0} 对中)，丢弃接头二聚体 {5:N0} 对 (切后长度 10/50/90%：{6}/{7}/{8} bp)",
            [メッセージID.アダプターの切りが少ない] = "[Warning] {0}：抽样读段中有 {1:F1}% 含有 {2} 接头，但只有 {3:F1}% 的读段对被切除；类似接头的序列可能属于基因组，或配对读段的重叠不符合预期",
            [メッセージID.重なる組を二重に数える] = "[Warning] {0}：使用 -q 0 时无法将去除接头的读段对中的 R2 排除在 k-mer 计数之外，重叠的读段对会被计数两次 (可能误读频谱)",
            [メッセージID.末端反復を深さで判定] = "[Info] contig {0} 闭合成环，read 起点也未堆积，但一段 {1} bp 区间的深度约为两倍；已按带 {1} bp 末端正向重复的线状基因组输出 (末端由深度确定，可能略偏向真实末端内侧)",
            [メッセージID.混入の疑い] = "[Info] {0} 条序列未与主基因组相连且深度远低于主基因组；已标记 contamination=suspected (疑为宿主或载体来源，未删除)",
            [メッセージID.本体が最長でない] = "[Warn] read 最多的组分 (总长 {0} bp) 不是最长的组分；请确认主基因组的选择是否正确",
            [メッセージID.深い別成分] = "[Warn] 组分 {0} ({1} bp) 未与主基因组相连，深度为主基因组的 {2:F1} 倍；可能是载体、质粒、卫星或缺陷基因组",
            [メッセージID.混入の判定を見送った] = "[Info] 主基因组组分在 200 bp 以上序列的总长 {1} bp 中仅占 {0} bp (主基因组可能已碎片化，或宿主占多数)，因此仅将远浅于主基因组 (相对深度低于 {2:F2}) 的序列标为污染",
            [メッセージID.本体グループ] = "[Info] 已将 {0} 个深度相近、互不相连的成分归为主体组 (合计 {1:N0} bp，深度为种子的 {2:F2}-{3:F2} 倍)。可能是分节基因组 (成分数不一定等于分节数)",
            [メッセージID.本体グループが多すぎる] = "[Info] 与主体深度相近的成分过多 ({0} 个，{1:N0} bp，疑似宿主)，主体保持为单一成分",
            [メッセージID.背景から本体を移した] = "[Info] 发现细胞规模的背景 ({0} 个成分，{1:N0} bp，疑似宿主)，已将更深的少数部分 ({2:F1} 倍) 作为主体",
            [メッセージID.背景だけ] = "[Warn] 发现细胞规模的背景 ({0} 个成分，{1:N0} bp) 但没有更深的少数部分，样本可能仅含宿主，或为巨型病毒",
            [メッセージID.ヘルプ_ログ水準] = "控制台日志详细程度 (默认：{0})；临时目录中的 {1} 始终保留完整日志",
        };

        #endregion

        #region 公開メソッド

        /// <summary>
        /// p_ID の書式文字列
        /// </summary>
        /// <param name="p_言語"></param>
        /// <param name="p_ID"></param>
        /// <returns></returns>
        public static string Get_書式(言語 p_言語, メッセージID p_ID)
        {
            var l_辞書 = Get_辞書(p_言語);
            return l_辞書 is not null && l_辞書.TryGetValue(p_ID, out var l_書式) ? l_書式 : C_辞書_英語.TryGetValue(p_ID, out var l_英語) ? l_英語 : p_ID.ToString();
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// その言語にこの ID の訳があるか
        /// </summary>
        /// <param name="p_言語"></param>
        /// <param name="p_ID"></param>
        /// <returns></returns>
        public static bool Has訳(言語 p_言語, メッセージID p_ID)
        {
            return Get_辞書(p_言語)?.ContainsKey(p_ID) == true;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// その言語の辞書
        /// </summary>
        /// <param name="p_言語"></param>
        /// <returns></returns>
        private static Dictionary<メッセージID, string>? Get_辞書(言語 p_言語)
        {
            return p_言語 switch
            {
                言語.英語 => C_辞書_英語,
                言語.日本語 => C_辞書_日本語,
                言語.中国語 => C_辞書_中国語,
                _ => null,
            };
        }

        #endregion
    }
}
