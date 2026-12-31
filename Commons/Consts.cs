namespace Tsugiki.Commons
{
    /// <summary>
    /// 定数定義クラス
    /// </summary>
    internal static class Consts
    {
        #region 定数

        /// <summary>
        /// 自動選択する k 長の上限
        /// </summary>
        public const int 自動k長の上限 = 63;

        /// <summary>
        /// 株が何本も混ざって細切れになったときに組み直す k 長
        /// </summary>
        public const int 細切れのときのk長 = 127;

        /// <summary>
        /// k-mer カウント時にメモリ上へ保持するカウントの総量の既定値の下限 (バイト)
        /// </summary>
        public const long メモリ予算の下限 = 768L * 1_024L * 1_024L;

        /// <summary>
        /// k-mer カウント時にメモリ上へ保持するカウントの総量の既定値の上限 (バイト)
        /// </summary>
        /// <remarks>
        /// 予算を超えた分は途中のファイルに吐き出すだけで、結果は変わらない。予算が大きいほど全体のメモリの山が高くなる
        /// (宿主の RNA の多いインフルエンザ PR8 で、予算 3.3 GB なら山 4.9 GB、2 GB なら 4.0 GB、時間は同じ)。
        /// ウイルスの試料では 2 GB で足りるので、大きな機械でもノート PC と同じ山に抑える。
        /// </remarks>
        public const long メモリ予算の上限 = 2L * 1_024L * 1_024L * 1_024L;

        /// <summary>
        /// k-mer カウント時のメモリ予算の既定値を、使えるメモリの何分の 1 にするか
        /// </summary>
        public const long メモリ予算の分母 = 4L;

        /// <summary>
        /// GC のヒープの上限を物理メモリ (コンテナでは制限) の百分率で表す設定の名前
        /// </summary>
        public const string GCヒープ上限の割合の設定名 = "GCHeapHardLimitPercent";

        /// <summary>
        /// GC のヒープの上限をバイト数で表す設定の名前 (-maxmem で実行中に設定し直す)
        /// </summary>
        public const string GCヒープ上限の設定名 = "GCHeapHardLimit";

        /// <summary>
        /// 百分率を割合に直すときの分母
        /// </summary>
        public const long 百分率の分母 = 100L;

        /// <summary>
        /// Phred オフセットの既定値
        /// </summary>
        public const int Phredオフセットの既定値 = 33;

        /// <summary>
        /// クオリティカットオフの既定値
        /// </summary>
        public const int クオリティカットオフの既定値 = 1;

        /// <summary>
        /// リードを間引くときに残す k-mer の深さの既定値
        /// </summary>
        public const ulong 間引き深さの既定値 = 100UL;

        /// <summary>
        /// -at auto でアダプターを切る、標本のうちアダプターの頭を含むリードの割合 (R1 と R2 の多いほう) の下限
        /// </summary>
        public const double アダプターを切る割合 = 0.01D;

        /// <summary>
        /// 本物の違い (準種や少数派の変異) とみる、泡の浅い側の割合の下限
        /// </summary>
        public const double 変異の最小割合 = 0.03D;

        /// <summary>
        /// 一時ディレクトリの既定値
        /// </summary>
        public const string 一時ディレクトリの既定値 = "temp";

        /// <summary>
        /// 許容 Phred オフセット
        /// </summary>
        public static readonly int[] 許容Phredオフセット = [33, 64,];

        /// <summary>
        /// ペアでは繋がるが重なりを確かめられなかった scaffold の繋ぎ目の印 (最終出力で長さ不明のギャップにする)
        /// </summary>
        public const char 未確認の繋ぎ目 = 'n';

        /// <summary>
        /// 曖昧でない塩基の文字
        /// </summary>
        public const string 塩基文字 = "ACGT";

        /// <summary>
        /// unitig の書き出し先のファイル名
        /// </summary>
        public const string Unitigファイル名 = "unitigs.fasta";

        /// <summary>
        /// 少数派の配列などを除いた、本体だけの書き出し先のファイル名
        /// </summary>
        public const string 本体ファイル名 = "main.fasta";

        /// <summary>
        /// 本体が砕けたときだけ書く、代表の配列の書き出し先のファイル名
        /// </summary>
        public const string 代表ファイル名 = "representative.fasta";

        /// <summary>
        /// 実行中に出した内容を全量残すファイル
        /// </summary>
        public const string ログファイル名 = "Tsugiki.log";

        /// <summary>
        /// 進捗ログ間隔
        /// </summary>
        public const ulong 進捗ログ間隔 = 100_000UL;

        /// <summary>
        /// 無効な塩基
        /// </summary>
        public const byte 無効な塩基 = 5;

        #endregion

        #region 内部クラス

        /// <summary>
        /// コマンドライン引数のキー
        /// </summary>
        public static class 引数キー
        {
            #region 定数

            /// <summary>
            /// リード 1 のパス
            /// </summary>
            public const string リード1のパス = "-1";

            /// <summary>
            /// リード 2 のパス
            /// </summary>
            public const string リード2のパス = "-2";

            /// <summary>
            /// Nanopore の長いリードのパス (これを指定すると長いリードだけで組み立てる)
            /// </summary>
            public const string 長リードのパス = "-ont";

            /// <summary>
            /// シングルエンドリードのパス
            /// </summary>
            public const string シングルのパス = "-s";

            /// <summary>
            /// k 長
            /// </summary>
            public const string k長 = "-k";

            /// <summary>
            /// kmer カットオフ
            /// </summary>
            public const string kmerカットオフ = "-kc";

            /// <summary>
            /// Phred オフセット
            /// </summary>
            public const string Phredオフセット = "-p";

            /// <summary>
            /// クオリティカットオフ
            /// </summary>
            public const string クオリティカットオフ = "-q";

            /// <summary>
            /// リードを間引くときに残す k-mer の深さ
            /// </summary>
            public const string 間引き深さ = "-nd";

            /// <summary>
            /// アダプターを切るかどうか
            /// </summary>
            public const string アダプター切り = "-at";

            /// <summary>
            /// タイル状のアンプリコンのデータとして扱うかどうか
            /// </summary>
            public const string アンプリコン = "-amp";

            /// <summary>
            /// タイル状のアンプリコンのプライマーのパス (-ont と併せて使う)
            /// </summary>
            public const string プライマー = "-primers";

            /// <summary>
            /// 少数派の違いの書き方
            /// </summary>
            public const string 変異の書き方 = "-vm";

            /// <summary>
            /// ヘルプ
            /// </summary>
            public const string ヘルプ = "-h";

            /// <summary>
            /// 一時ディレクトリ
            /// </summary>
            public const string 一時ディレクトリ = "-t";

            /// <summary>
            /// 一時ディレクトリ削除
            /// </summary>
            public const string 一時ディレクトリ削除 = "-rt";

            /// <summary>
            /// 言語
            /// </summary>
            public const string 言語 = "-lang";

            /// <summary>
            /// バージョン
            /// </summary>
            public const string バージョン = "-v";

            /// <summary>
            /// スレッド数
            /// </summary>
            public const string スレッド数 = "-th";

            /// <summary>
            /// メモリ予算
            /// </summary>
            public const string メモリ予算 = "-mem";

            /// <summary>
            /// メモリの上限 (GC のヒープ全体)
            /// </summary>
            public const string メモリ上限 = "-maxmem";

            /// <summary>
            /// 中間データをメモリに置く
            /// </summary>
            public const string オンメモリ = "-inmem";

            /// <summary>
            /// ログ水準
            /// </summary>
            public const string ログ水準 = "-log";

            #endregion
        }

        /// <summary>
        /// -lang が束ねる値
        /// </summary>
        public static class 言語名
        {
            #region 定数

            /// <summary>
            /// 英語
            /// </summary>
            public const string 英語 = "en";

            /// <summary>
            /// 日本語
            /// </summary>
            public const string 日本語 = "ja";

            /// <summary>
            /// 中国語
            /// </summary>
            public const string 中国語 = "zh";

            #endregion
        }

        /// <summary>
        /// -vm に指定できる値
        /// </summary>
        public static class 変異の書き方名
        {
            #region 定数

            /// <summary>
            /// 多数側を通しで 1 本にし、少数側を別の配列に書く
            /// </summary>
            public const string 通す = "through";

            /// <summary>
            /// 違いの所で切ったまま、両方の枝に印を付ける
            /// </summary>
            public const string 切る = "cut";

            #endregion
        }

        /// <summary>
        /// -at に指定できる値
        /// </summary>
        public static class アダプター切り名
        {
            #region 定数

            /// <summary>
            /// 自動
            /// </summary>
            public const string 自動 = "auto";

            /// <summary>
            /// 常に
            /// </summary>
            public const string 常に = "on";

            /// <summary>
            /// しない
            /// </summary>
            public const string しない = "off";

            #endregion
        }

        /// <summary>
        /// -log に指定できる水準名
        /// </summary>
        public static class ログ水準名
        {
            #region 定数

            /// <summary>
            /// 最小
            /// </summary>
            public const string 最小 = "quiet";

            /// <summary>
            /// 標準
            /// </summary>
            public const string 標準 = "normal";

            /// <summary>
            /// 詳細
            /// </summary>
            public const string 詳細 = "verbose";

            #endregion
        }

        /// <summary>
        /// 画面の内訳の行の字下げ
        /// </summary>
        public const string 画面の内訳の字下げ = "    ";

        /// <summary>
        /// 画面の内訳の項目の区切り
        /// </summary>
        public static class 画面の内訳の区切り
        {
            /// <summary>
            /// 日本語
            /// </summary>
            public const string 日本語 = "、";

            /// <summary>
            /// 英語
            /// </summary>
            public const string 英語 = ", ";

            /// <summary>
            /// 中国語
            /// </summary>
            public const string 中国語 = "，";
        }

        /// <summary>
        /// 文言の先頭に付ける目印
        /// </summary>
        public static class ログ目印
        {
            #region 定数

            /// <summary>
            /// 内部の判断過程
            /// </summary>
            public const string 詳細 = "[Debug]";

            /// <summary>
            /// 完全長の判定
            /// </summary>
            public const string 完全性 = "[Complete]";

            /// <summary>
            /// レポートの出力先
            /// </summary>
            public const string レポート = "[Report]";

            #endregion
        }

        /// <summary>
        /// IUPAC の塩基文字
        /// </summary>
        public static class 塩基コード
        {
            #region 定数

            /// <summary>
            /// アデニン
            /// </summary>
            public const char A = 'A';

            /// <summary>
            /// シトシン
            /// </summary>
            public const char C = 'C';

            /// <summary>
            /// グアニン
            /// </summary>
            public const char G = 'G';

            /// <summary>
            /// チミン
            /// </summary>
            public const char T = 'T';

            /// <summary>
            /// A または G
            /// </summary>
            public const char R = 'R';

            /// <summary>
            /// C または T
            /// </summary>
            public const char Y = 'Y';

            /// <summary>
            /// C または G
            /// </summary>
            public const char S = 'S';

            /// <summary>
            /// A または T
            /// </summary>
            public const char W = 'W';

            /// <summary>
            /// G または T
            /// </summary>
            public const char K = 'K';

            /// <summary>
            /// A または C
            /// </summary>
            public const char M = 'M';

            /// <summary>
            /// C、G または T
            /// </summary>
            public const char B = 'B';

            /// <summary>
            /// A、G または T
            /// </summary>
            public const char D = 'D';

            /// <summary>
            /// A、C または T
            /// </summary>
            public const char H = 'H';

            /// <summary>
            /// A、C または G
            /// </summary>
            public const char V = 'V';

            /// <summary>
            /// A、C、G または T
            /// </summary>
            public const char N = 'N';

            #endregion
        }

        /// <summary>
        /// 塩基の内部表現
        /// </summary>
        public static class 塩基ID
        {
            #region 定数

            /// <summary>
            /// アデニン
            /// </summary>
            public const byte A = 1;

            /// <summary>
            /// シトシン
            /// </summary>
            public const byte C = 2;

            /// <summary>
            /// グアニン
            /// </summary>
            public const byte G = 3;

            /// <summary>
            /// チミン
            /// </summary>
            public const byte T = 4;

            #endregion
        }

        #endregion
    }
}
