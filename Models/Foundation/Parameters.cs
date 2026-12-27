using Tsugiki.Commons;

namespace Tsugiki.Models.Foundation
{
    /// <summary>
    /// 実行時引数
    /// </summary>
    internal class Parameters
    {
        #region 定数

        /// <summary>
        /// k 長の正数制約メッセージ
        /// </summary>
        private const string C_k長の正数制約メッセージ = "Please make the value of kmer a positive integer";

        /// <summary>
        /// k 長の奇数制約メッセージ
        /// </summary>
        private const string C_k長の奇数制約メッセージ = "Please make the value of kmer an odd number: an even k-mer can equal its own reverse complement, which breaks the canonical form";

        /// <summary>
        /// k-mer カットオフの正数制約メッセージ
        /// </summary>
        private const string C_kmer閾値の正数制約メッセージ = "Please make the value of kmer cut off a positive integer";

        /// <summary>
        /// 選択肢の区切り
        /// </summary>
        private const string C_選択肢区切り = " or ";

        /// <summary>
        /// スレッド数の正数制約メッセージ
        /// </summary>
        private const string C_スレッド数の正数制約メッセージ = "Please make the value of thread count a positive integer";

        /// <summary>
        /// 項目区切り
        /// </summary>
        private const string C_項目区切り = ", ";

        /// <summary>
        /// メモリ予算の見出し
        /// </summary>
        private const string C_メモリ予算の見出し = "counting memory budget";

        /// <summary>
        /// オンメモリのときのメモリ予算の見出し
        /// </summary>
        private const string C_オンメモリのメモリ予算の見出し = "k-mer counting buffer per pass (runs stay in memory, not a total cap)";

        /// <summary>
        /// メモリ上限の見出し
        /// </summary>
        private const string C_メモリ上限の見出し = "memory limit (GC heap)";

        /// <summary>
        /// メモリ上限を指定しないときの表示
        /// </summary>
        private const string C_メモリ上限なしの表示 = "none";

        /// <summary>
        /// 間引かないときの表示
        /// </summary>
        private const string C_間引かない表示 = "off";

        /// <summary>
        /// あとで自動で決める設定の表示
        /// </summary>
        private const string C_自動の表示 = "auto";

        /// <summary>
        /// 自動で決めた値に添える印
        /// </summary>
        private const string C_自動の印 = " (auto)";

        /// <summary>
        /// パスの一覧の区切り
        /// </summary>
        private const string C_パス一覧の区切り = ",";

        /// <summary>
        /// 逆リードを指定しないときの表示
        /// </summary>
        private const string C_逆リード未指定表示 = "-";

        /// <summary>
        /// k-mer カットオフの既定値
        /// </summary>
        private const int C_kmerカットオフの既定値 = 2;

        /// <summary>
        /// k 長の既定値
        /// </summary>
        private const int C_k長の既定値 = 31;

        #endregion

        #region 内部変数

        /// <summary>
        /// リード 1 のパスの一覧
        /// </summary>
        private List<string> _順リードのパス群 = [];

        /// <summary>
        /// リード 2 のパスの一覧
        /// </summary>
        private List<string> _逆リードのパス群 = [];

        /// <summary>
        /// 長いリードのパス
        /// </summary>
        private string _長リードのパス = string.Empty;

        /// <summary>
        /// プライマーのパス
        /// </summary>
        private string _プライマーのパス = string.Empty;

        /// <summary>
        /// シングルエンドのパスの一覧
        /// </summary>
        private List<string> _シングルのパス群 = [];

        /// <summary>
        /// k 長
        /// </summary>
        private int _k長 = C_k長の既定値;

        /// <summary>
        /// k-mer カットオフ
        /// </summary>
        private ulong _kmerカットオフ = C_kmerカットオフの既定値;

        /// <summary>
        /// Phred オフセット
        /// </summary>
        private int _Phredオフセット = Consts.Phredオフセットの既定値;

        /// <summary>
        /// ライブラリごとの Phred オフセット (推定値)
        /// </summary>
        private List<int> _Phredオフセット群 = [];

        /// <summary>
        /// ライブラリごとの代表リード長
        /// </summary>
        private List<int> _ライブラリのリード長 = [];

        /// <summary>
        /// アダプターを切ったリードのファイル (ライブラリの番号ごと)
        /// </summary>
        private readonly Dictionary<int, (string A_順リード, string A_逆リード)> _切ったリード群 = [];

        /// <summary>
        /// スレッド数
        /// </summary>
        private int _スレッド数 = Environment.ProcessorCount;

        #endregion

        #region プロパティ

        /// <summary>
        /// リード 1 のパス (複数ライブラリならカンマ区切り)
        /// </summary>
        public string A_順リードのパス
        {
            get => string.Join(C_パス一覧の区切り, this.A_ライブラリ群.Select(x => x.A_順リード));
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Read1's path {l_パス} is not found");
                    }
                }

                this._順リードのパス群 = l_群;
            }
        }

        /// <summary>
        /// リード 2 のパス (複数ライブラリならカンマ区切り)
        /// </summary>
        public string A_逆リードのパス
        {
            get => string.Join(C_パス一覧の区切り, this.A_ライブラリ群.Select(x => string.IsNullOrWhiteSpace(x.A_逆リード) ? C_逆リード未指定表示 : x.A_逆リード));
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Read2's path {l_パス} is not found");
                    }
                }

                this._逆リードのパス群 = l_群;
            }
        }

        /// <summary>
        /// Nanopore の長いリードのパス (指定がなければ空)
        /// </summary>
        public string A_長リードのパス
        {
            get => this._長リードのパス;
            set => this._長リードのパス = File.Exists(value) ? value : throw new ArgumentException($"Long read's path {value} is not found");
        }

        /// <summary>
        /// アンプリコンのプライマーのパス (指定がなければ空)
        /// </summary>
        public string A_プライマーのパス
        {
            get => this._プライマーのパス;
            set => this._プライマーのパス = File.Exists(value) ? value : throw new ArgumentException($"Primer file {value} is not found");
        }

        /// <summary>
        /// 長いリードをタイル状のアンプリコンとして組み立てるか (プライマーか -amp on の指定)
        /// </summary>
        public bool A_Isアンプリコンの長いリード => this.A_長リードのパス.Length > 0 && (this.A_プライマーのパス.Length > 0 || this.A_アンプリコン扱い == アンプリコン扱い.常に);

        /// <summary>
        /// シングルエンドのライブラリのパス (カンマ区切り)
        /// </summary>
        public string A_シングルのパス
        {
            get => string.Join(C_パス一覧の区切り, this._シングルのパス群);
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Single-end read's path {l_パス} is not found");
                    }
                }

                this._シングルのパス群 = l_群;
            }
        }

        /// <summary>
        /// ライブラリごとのリードの組 (シングルエンドは逆リードが空)
        /// </summary>
        public IReadOnlyList<(string A_順リード, string A_逆リード)> A_ライブラリ群 => this.Get_入力からのライブラリ群();

        /// <summary>
        /// ライブラリの数
        /// </summary>
        public int A_ライブラリ数 => this.A_ライブラリ群.Count;

        /// <summary>
        /// -1 で指定したリードのファイルの数
        /// </summary>
        public int A_順リードの指定数 => this._順リードのパス群.Count;

        /// <summary>
        /// 逆リードの指定があるか
        /// </summary>
        public bool A_Has逆リードの指定 => this._逆リードのパス群.Count > 0;

        /// <summary>
        /// ペアを持つライブラリがあるか
        /// </summary>
        public bool A_Hasペア => this.A_ライブラリ群.Any(x => !string.IsNullOrWhiteSpace(x.A_逆リード));

        /// <summary>
        /// リード 1 と 2 でライブラリの数が揃っているか
        /// </summary>
        public bool A_Isライブラリ数が一致 => this._逆リードのパス群.Count is 0 || this._逆リードのパス群.Count == this._順リードのパス群.Count;

        /// <summary>
        /// ライブラリごとの代表リード長 (観測値)
        /// </summary>
        public IReadOnlyList<int> A_ライブラリのリード長 => this._ライブラリのリード長;

        /// <summary>
        /// -k が明示的に指定されたかどうか
        /// </summary>
        public bool A_Isk長明示指定 { get; private set; }

        /// <summary>
        /// k 長
        /// </summary>
        public int A_k長
        {
            get => this._k長;
            set
            {
                if (value <= 0)
                {
                    throw new ArgumentException(C_k長の正数制約メッセージ);
                }

                this._k長 = value;
                this.A_Isk長明示指定 = true;
            }
        }

        /// <summary>
        /// -kc が明示的に指定されたかどうか
        /// </summary>
        public bool A_Iskmerカットオフ明示指定 { get; private set; }

        /// <summary>
        /// k-mer カットオフ
        /// </summary>
        public ulong A_kmerカットオフ
        {
            get => this._kmerカットオフ;
            set
            {
                if (value <= 0UL)
                {
                    throw new ArgumentException(C_kmer閾値の正数制約メッセージ);
                }

                this._kmerカットオフ = value;
                this.A_Iskmerカットオフ明示指定 = true;
            }
        }

        /// <summary>
        /// -p が明示的に指定されたかどうか
        /// </summary>
        public bool A_IsPhred明示指定 { get; private set; }

        /// <summary>
        /// Phred オフセット
        /// </summary>
        public int A_Phredオフセット
        {
            get => this._Phredオフセット;
            set
            {
                if (!Consts.許容Phredオフセット.Contains(value))
                {
                    throw new ArgumentException($"Phred value must be {string.Join(C_選択肢区切り, Consts.許容Phredオフセット)}");
                }

                this._Phredオフセット = value;
                this._Phredオフセット群 = [];
                this.A_IsPhred明示指定 = true;
            }
        }

        /// <summary>
        /// クオリティカットオフ
        /// </summary>
        public int A_クオリティカットオフ { get; set; } = Consts.クオリティカットオフの既定値;

        /// <summary>
        /// リードを間引くときに残す k-mer の深さ (0 なら間引かない)
        /// </summary>
        public ulong A_間引き深さ { get; set; } = Consts.間引き深さの既定値;

        /// <summary>
        /// アダプターを切るかどうか
        /// </summary>
        public アダプター切り A_アダプター切り { get; set; } = アダプター切り.自動;

        /// <summary>
        /// タイル状のアンプリコンのデータとして扱うかどうか (-amp の指定)
        /// </summary>
        public アンプリコン扱い A_アンプリコン扱い { get; set; } = アンプリコン扱い.自動;

        /// <summary>
        /// タイル状のアンプリコンのデータとして扱うと決めたか (自動なら、リードの先頭の積み上がりを見て決めた結果)
        /// </summary>
        public bool A_Isアンプリコン { get; set; }

        /// <summary>
        /// 本物の違いとみた泡の書き方
        /// </summary>
        public 変異の書き方 A_変異の書き方 { get; set; } = 変異の書き方.通す;

        /// <summary>
        /// k-mer カウント時にメモリ上へ保持するカウントの総量 (バイト)
        /// </summary>
        public long A_メモリ予算バイト数 { get; private set; } = Util.Get_既定のメモリ予算();

        /// <summary>
        /// メモリ量の指定
        /// </summary>
        public string A_メモリ予算 { get => Util.Get_表示用メモリサイズ(this.A_メモリ予算バイト数); set => this.A_メモリ予算バイト数 = Util.V_変換_メモリサイズ(value); }

        /// <summary>
        /// 実行全体の GC のヒープの上限 (バイト)、指定しなければ null
        /// </summary>
        public long? A_メモリ上限バイト数 { get; private set; }

        /// <summary>
        /// メモリの上限の指定
        /// </summary>
        public string? A_メモリ上限 { get => this.A_メモリ上限バイト数 is { } l_バイト数 ? Util.Get_表示用メモリサイズ(l_バイト数) : null; set => this.A_メモリ上限バイト数 = value is null ? null : Util.V_変換_メモリサイズ(value); }

        /// <summary>
        /// ヘルプモードか
        /// </summary>
        public bool A_Isヘルプモード { get; set; } = false;

        /// <summary>
        /// バージョン表示モードか
        /// </summary>
        public bool A_Isバージョンモード { get; set; } = false;

        /// <summary>
        /// 表示に使う言語
        /// </summary>
        public 言語 A_言語 { get; set; } = 言語.日本語;

        /// <summary>
        /// 画面へ出すログの量
        /// </summary>
        public ログ水準 A_ログ水準 { get; set; } = ログ水準.標準;

        /// <summary>
        /// 中間データをディスクではなくメモリに置くか
        /// </summary>
        public bool A_Isオンメモリ { get; set; } = false;

        /// <summary>
        /// 一時ディレクトリ (出力先も兼ねる)
        /// </summary>
        public string A_一時ディレクトリ { get; set; } = Consts.一時ディレクトリの既定値;

        /// <summary>
        /// 終わったあとに一時ファイルを消すか
        /// </summary>
        public bool A_Is一時ディレクトリ削除 { get; set; } = false;

        /// <summary>
        /// 並列に使うスレッド数
        /// </summary>
        public int A_スレッド数
        {
            get => this._スレッド数;
            set
            {
                if (value <= 0)
                {
                    throw new ArgumentException(C_スレッド数の正数制約メッセージ);
                }

                this._スレッド数 = value;
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ライブラリごとの代表リード長を置く
        /// </summary>
        /// <param name="p_長さ群">ライブラリ順のリード長</param>
        public void Set_ライブラリのリード長(IEnumerable<int> p_長さ群)
        {
            this._ライブラリのリード長 = [.. p_長さ群];
        }

        /// <summary>
        /// ライブラリのリードを、アダプターを切ったファイルに差し替える (以後の処理はすべてこちらを読む。置き場に書いたファイルもあるので、在るかは確かめない)
        /// </summary>
        /// <param name="p_番号">ライブラリの番号 (0 始まり)</param>
        /// <param name="p_順リード">切ったリード 1</param>
        /// <param name="p_逆リード">切ったリード 2</param>
        public void Set_切ったリード(int p_番号, string p_順リード, string p_逆リード)
        {
            this._切ったリード群[p_番号] = (p_順リード, p_逆リード);
        }

        /// <summary>
        /// そのライブラリの Phred オフセット
        /// </summary>
        /// <param name="p_ライブラリ番号">0 起点のライブラリ番号</param>
        /// <returns></returns>
        public int Get_Phredオフセット(int p_ライブラリ番号)
        {
            return this.A_IsPhred明示指定 || p_ライブラリ番号 >= this._Phredオフセット群.Count ? this._Phredオフセット : this._Phredオフセット群[p_ライブラリ番号];
        }

        /// <summary>
        /// そのライブラリの Phred オフセットを推定値として置く
        /// </summary>
        /// <param name="p_ライブラリ番号">0 起点のライブラリ番号</param>
        /// <param name="p_オフセット">置くオフセット</param>
        public void Set_推定Phredオフセット(int p_ライブラリ番号, int p_オフセット)
        {
            while (this._Phredオフセット群.Count <= p_ライブラリ番号)
            {
                this._Phredオフセット群.Add(this._Phredオフセット);
            }

            this._Phredオフセット群[p_ライブラリ番号] = p_オフセット;
            if (p_ライブラリ番号 == 0)
            {
                this.Set_推定Phredオフセット(p_オフセット);
            }
        }

        /// <summary>
        /// -k で指定された k を設定する (偶数の k-mer はそれ自身の逆相補と一致しうるので受け付けない)
        /// </summary>
        /// <param name="p_k長">指定された k 長</param>
        public void Set_指定k長(int p_k長)
        {
            if (p_k長 % 2 == 0)
            {
                throw new ArgumentException(C_k長の奇数制約メッセージ);
            }

            this.A_k長 = p_k長;
        }

        /// <summary>
        /// k-mer カウント時のメモリ予算を、メモリの上限から決め直す (-mem を指定せず -maxmem を指定したとき)<br/>
        /// 上限を使えるメモリとみて、その 1/8 を下限と上限の間に収める (Util.Get_メモリ予算)
        /// </summary>
        public void Set_メモリ上限からのメモリ予算()
        {
            if (this.A_メモリ上限バイト数 is { } l_上限)
            {
                this.A_メモリ予算バイト数 = Util.Get_メモリ予算(l_上限, 0L);
            }
        }

        /// <summary>
        /// 推定結果から k 長を設定する
        /// </summary>
        /// <param name="p_k長">推定して得られた k 長</param>
        public void Set_推定k長(int p_k長)
        {
            var l_Is明示指定済み = this.A_Isk長明示指定;
            this.A_k長 = p_k長;
            this.A_Isk長明示指定 = l_Is明示指定済み;
        }

        /// <summary>
        /// 推定結果から k-mer カットオフを設定する
        /// </summary>
        /// <param name="p_カットオフ">推定して得られたカットオフ</param>
        public void Set_推定kmerカットオフ(ulong p_カットオフ)
        {
            var l_Is明示指定済み = this.A_Iskmerカットオフ明示指定;
            this.A_kmerカットオフ = p_カットオフ;
            this.A_Iskmerカットオフ明示指定 = l_Is明示指定済み;
        }

        /// <summary>
        /// k 長とカットオフだけを変えた写しを作る (元の設定は変わらない)
        /// </summary>
        /// <param name="p_k長">写しの k 長</param>
        /// <param name="p_カットオフ">写しの k-mer カットオフ (0 なら自動で決める)</param>
        /// <returns>写し</returns>
        public Parameters Get_kを変えた写し(int p_k長, ulong p_カットオフ)
        {
            var l_写し = (Parameters)this.MemberwiseClone();
            l_写し.Set_推定k長(p_k長);
            if (p_カットオフ > 0UL)
            {
                l_写し.A_kmerカットオフ = p_カットオフ;
            }

            return l_写し;
        }

        /// <summary>
        /// 推定結果から Phred オフセットを設定する
        /// </summary>
        /// <param name="p_オフセット">推定して得られた Phred オフセット</param>
        public void Set_推定Phredオフセット(int p_オフセット)
        {
            var l_Is明示指定済み = this.A_IsPhred明示指定;
            this.A_Phredオフセット = p_オフセット;
            this.A_IsPhred明示指定 = l_Is明示指定済み;
        }

        #endregion

        #region 継承メソッド

        /// <summary>
        /// (オーバーライド) 実行時引数を表す文字列を返す
        /// </summary>
        /// <returns></returns>
        public override string ToString()
        {
            // 長いリードの組み立てに関わらない設定は、効くと誤解されないよう書かない
            var l_Is長いリード = this.A_長リードのパス.Length > 0;
            List<string> l_行群 = [string.Empty, "============= Parameters =============", string.Empty];
            if (l_Is長いリード)
            {
                l_行群.Add($"long reads: {this.A_長リードのパス}");
            }

            if (this.A_ライブラリ群.Count > 0)
            {
                l_行群.Add(this.Get_ライブラリ表示());
            }

            if (this.A_プライマーのパス.Length > 0)
            {
                l_行群.Add($"primers: {this.A_プライマーのパス}");
            }

            if (!l_Is長いリード)
            {
                l_行群.Add($"kmer: {this.A_k長}{(this.A_Isk長明示指定 ? string.Empty : C_自動の印)}");
                l_行群.Add($"kmer cutoff: {(this.A_Iskmerカットオフ明示指定 ? this.A_kmerカットオフ.ToString(System.Globalization.CultureInfo.InvariantCulture) : C_自動の表示)}");
                l_行群.Add($"phred: {(this._Phredオフセット群.Count > 1 ? string.Join(C_項目区切り, this._Phredオフセット群) : this.A_Phredオフセット.ToString())}");
                l_行群.Add($"quality cutoff: {this.A_クオリティカットオフ}");
                l_行群.Add($"depth thinning target: {(this.A_間引き深さ == 0UL ? C_間引かない表示 : this.A_間引き深さ.ToString(System.Globalization.CultureInfo.InvariantCulture))}");
                l_行群.Add($"adapter trimming: {Get_アダプター切り名(this.A_アダプター切り)}");
            }

            l_行群.Add($"amplicon: {Get_アンプリコン扱い名(this.A_アンプリコン扱い)}");
            if (!l_Is長いリード)
            {
                l_行群.Add($"minor variants: {(this.A_変異の書き方 == 変異の書き方.切る ? Consts.変異の書き方名.切る : Consts.変異の書き方名.通す)}");
                l_行群.Add($"{(this.A_Isオンメモリ ? C_オンメモリのメモリ予算の見出し : C_メモリ予算の見出し)}: {this.A_メモリ予算}");
            }

            l_行群.Add($"{C_メモリ上限の見出し}: {this.A_メモリ上限 ?? C_メモリ上限なしの表示}");
            l_行群.Add($"keep intermediate data in memory: {this.A_Isオンメモリ}");
            l_行群.Add($"output directory: {this.A_一時ディレクトリ}");
            l_行群.Add($"delete intermediate files when finished: {this.A_Is一時ディレクトリ削除}");
            l_行群.Add($"thread count: {this.A_スレッド数}");
            l_行群.Add($"message language: {Get_言語名(this.A_言語)}");
            l_行群.Add($"console log level: {Get_ログ水準名(this.A_ログ水準)}");
            l_行群.AddRange([string.Empty, "======================================", string.Empty]);
            return string.Join(Environment.NewLine, l_行群);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 実行時引数で指定されたライブラリの一覧を組み立てる (アダプターを切った差し替えは含まない)
        /// </summary>
        /// <returns></returns>
        private List<(string A_順リード, string A_逆リード)> Get_指定されたライブラリ群()
        {
            List<(string A_順リード, string A_逆リード)> l_群 = this._逆リードのパス群.Count > 0 ? [.. this._順リードのパス群.Select((x, i) => (x, i < this._逆リードのパス群.Count ? this._逆リードのパス群[i] : string.Empty))] : [.. this._順リードのパス群.Select(x => (x, string.Empty))];
            l_群.AddRange(this._シングルのパス群.Select(x => (x, string.Empty)));
            return l_群;
        }

        /// <summary>
        /// 実行時引数からライブラリの一覧を組み立てる (アダプターを切ったライブラリは切ったファイルに差し替える)
        /// </summary>
        /// <returns></returns>
        private List<(string A_順リード, string A_逆リード)> Get_入力からのライブラリ群()
        {
            var l_群 = this.Get_指定されたライブラリ群();
            foreach (var (l_番号, l_切った) in this._切ったリード群)
            {
                l_群[l_番号] = l_切った;
            }

            return l_群;
        }

        /// <summary>
        /// -at に書く綴り
        /// </summary>
        /// <param name="p_切り方">綴りへ変換する切り方</param>
        /// <returns>-at に書く綴り</returns>
        private static string Get_アダプター切り名(アダプター切り p_切り方)
        {
            return p_切り方 switch
            {
                アダプター切り.常に => Consts.アダプター切り名.常に,
                アダプター切り.しない => Consts.アダプター切り名.しない,
                _ => Consts.アダプター切り名.自動,
            };
        }

        /// <summary>
        /// -amp に書く綴り
        /// </summary>
        /// <param name="p_扱い">綴りへ変換する扱い</param>
        /// <returns>-amp に書く綴り</returns>
        private static string Get_アンプリコン扱い名(アンプリコン扱い p_扱い)
        {
            return p_扱い switch
            {
                アンプリコン扱い.常に => Consts.アダプター切り名.常に,
                アンプリコン扱い.しない => Consts.アダプター切り名.しない,
                _ => Consts.アダプター切り名.自動,
            };
        }

        /// <summary>
        /// -log に書く綴り
        /// </summary>
        /// <param name="p_水準">綴りへ変換するログ水準</param>
        /// <returns>-log に書く綴り</returns>
        private static string Get_ログ水準名(ログ水準 p_水準)
        {
            return p_水準 switch
            {
                ログ水準.最小 => Consts.ログ水準名.最小,
                ログ水準.詳細 => Consts.ログ水準名.詳細,
                _ => Consts.ログ水準名.標準,
            };
        }

        /// <summary>
        /// -lang に書く綴り
        /// </summary>
        /// <param name="p_言語">綴りへ変換する言語</param>
        /// <returns>-lang に書く綴り</returns>
        private static string Get_言語名(言語 p_言語)
        {
            return p_言語 switch
            {
                言語.日本語 => Consts.言語名.日本語,
                言語.中国語 => Consts.言語名.中国語,
                _ => Consts.言語名.英語,
            };
        }

        /// <summary>
        /// カンマ区切りのパス指定を 1 本ずつに分ける
        /// </summary>
        /// <param name="p_指定">カンマ区切りのパス</param>
        /// <returns></returns>
        private static List<string> Get_パス群(string? p_指定)
        {
            return string.IsNullOrWhiteSpace(p_指定) ? [] : [.. p_指定.Split(',').Select(x => x.Trim()).Where(x => x.Length > 0)];
        }

        /// <summary>
        /// ライブラリごとに行を分けた入力の一覧
        /// </summary>
        /// <returns></returns>
        private string Get_ライブラリ表示()
        {
            // 入力として指定されたファイルを見せる (アダプターを切って差し替えたことはログに別に書く)
            List<string> l_行群 = [];
            var l_入力群 = this.Get_指定されたライブラリ群();
            for (var i = 0; i < l_入力群.Count; i++)
            {
                var (l_順リード, l_逆リード) = l_入力群[i];
                if (string.IsNullOrWhiteSpace(l_逆リード))
                {
                    l_行群.Add(FormattableString.Invariant($"lib{i + 1} single: {l_順リード}"));
                    continue;
                }

                l_行群.Add(FormattableString.Invariant($"lib{i + 1} read1: {l_順リード}"));
                l_行群.Add(FormattableString.Invariant($"lib{i + 1} read2: {l_逆リード}"));
            }

            return string.Join(Environment.NewLine, l_行群);
        }

        #endregion
    }
}
