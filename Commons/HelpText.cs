using System.Text;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;

namespace Tsugiki.Commons
{
    /// <summary>
    /// 概要表示 (引数なし・-v) とヘルプ (-h) の本文を組み立てる
    /// </summary>
    internal static class HelpText
    {
        #region 定数

        /// <summary>
        /// 選択肢区切り
        /// </summary>
        private const string C_選択肢区切り = " or ";

        /// <summary>
        /// 説明を書き始める桁
        /// </summary>
        private const int C_説明の開始桁 = 20;

        /// <summary>
        /// 入力形式 (パス)
        /// </summary>
        private const string C_形式_パス = "path";

        /// <summary>
        /// 入力形式 (整数)
        /// </summary>
        private const string C_形式_整数 = "int";

        /// <summary>
        /// 入力形式 (容量)
        /// </summary>
        private const string C_形式_容量 = "size";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 名前とバージョン
        /// </summary>
        /// <returns></returns>
        public static string Get_概要()
        {
            return new StringBuilder().AppendLine().AppendLine(Messages.Get_文言(メッセージID.概要_説明)).AppendLine(Messages.Get_文言(メッセージID.概要_バージョン, Util.Get_バージョン())).ToString();
        }

        /// <summary>
        /// ヘルプの全文を組み立てて返す
        /// </summary>
        /// <returns>ヘルプの全文</returns>
        public static string Get_ヘルプ()
        {
            var l_文 = new StringBuilder(Get_概要()).AppendLine(Messages.Get_文言(メッセージID.ヘルプ_使い方, Consts.引数キー.リード1のパス, Consts.引数キー.リード2のパス));
            V_追加_節(l_文, メッセージID.ヘルプ節_入力);
            V_追加_行(l_文, $"{Consts.引数キー.リード1のパス} <{C_形式_パス}>", メッセージID.ヘルプ_リード1);
            V_追加_行(l_文, $"{Consts.引数キー.リード2のパス} <{C_形式_パス}>", メッセージID.ヘルプ_リード2);
            V_追加_行(l_文, $"{Consts.引数キー.シングルのパス} <{C_形式_パス}>", メッセージID.ヘルプ_シングル);
            V_追加_行(l_文, $"{Consts.引数キー.長リードのパス} <{C_形式_パス}>", メッセージID.ヘルプ_長リード);
            V_追加_行(l_文, $"{Consts.引数キー.プライマー} <{C_形式_パス}>", メッセージID.ヘルプ_プライマー);
            V_追加_節(l_文, メッセージID.ヘルプ節_kmerと品質);
            V_追加_行(l_文, $"{Consts.引数キー.k長} <{C_形式_整数}>", メッセージID.ヘルプ_k長, Consts.自動k長の上限, Consts.細切れのときのk長);
            V_追加_行(l_文, $"{Consts.引数キー.kmerカットオフ} <{C_形式_整数}>", メッセージID.ヘルプ_kmerカットオフ);
            V_追加_行(l_文, $"{Consts.引数キー.Phredオフセット} <{C_形式_整数}>", メッセージID.ヘルプ_Phred, string.Join(C_選択肢区切り, Consts.許容Phredオフセット), Consts.Phredオフセットの既定値);
            V_追加_行(l_文, $"{Consts.引数キー.クオリティカットオフ} <{C_形式_整数}>", メッセージID.ヘルプ_クオリティカットオフ, Consts.クオリティカットオフの既定値);
            V_追加_行(l_文, $"{Consts.引数キー.間引き深さ} <{C_形式_整数}>", メッセージID.ヘルプ_間引き深さ, Consts.間引き深さの既定値);
            V_追加_行(l_文, $"{Consts.引数キー.アダプター切り} <{Consts.アダプター切り名.自動}|{Consts.アダプター切り名.常に}|{Consts.アダプター切り名.しない}>", メッセージID.ヘルプ_アダプター切り, Consts.アダプター切り名.自動, Consts.アダプター切り名.常に, Consts.アダプター切り名.しない, Consts.アダプターを切る割合 * 100D);
            V_追加_行(l_文, $"{Consts.引数キー.アンプリコン} <{Consts.アダプター切り名.自動}|{Consts.アダプター切り名.常に}|{Consts.アダプター切り名.しない}>", メッセージID.ヘルプ_アンプリコン, Consts.アダプター切り名.自動, Consts.アダプター切り名.常に, Consts.アダプター切り名.しない, AmpliconSniffer.C_積み上がりの割合の下限 * 100D);
            V_追加_行(l_文, $"{Consts.引数キー.変異の書き方} <{Consts.変異の書き方名.通す}|{Consts.変異の書き方名.切る}>", メッセージID.ヘルプ_変異の書き方, Consts.変異の書き方名.通す, Consts.変異の書き方名.切る, Consts.変異の最小割合 * 100D);
            V_追加_行(l_文, $"{Consts.引数キー.メモリ予算} <{C_形式_容量}>", メッセージID.ヘルプ_メモリ予算, Util.Get_表示用メモリサイズ(Util.Get_既定のメモリ予算()));
            V_追加_行(l_文, $"{Consts.引数キー.メモリ上限} <{C_形式_容量}>", メッセージID.ヘルプ_メモリ上限);
            V_追加_節(l_文, メッセージID.ヘルプ節_出力とその他);
            V_追加_行(l_文, $"{Consts.引数キー.一時ディレクトリ} <{C_形式_パス}>", メッセージID.ヘルプ_一時ディレクトリ, Consts.一時ディレクトリの既定値);
            V_追加_行(l_文, Consts.引数キー.一時ディレクトリ削除, メッセージID.ヘルプ_一時ディレクトリ削除);
            V_追加_行(l_文, Consts.引数キー.オンメモリ, メッセージID.ヘルプ_オンメモリ);
            V_追加_行(l_文, $"{Consts.引数キー.スレッド数} <{C_形式_整数}>", メッセージID.ヘルプ_スレッド数);
            V_追加_行(l_文, $"{Consts.引数キー.言語} <{Consts.言語名.日本語}|{Consts.言語名.英語}|{Consts.言語名.中国語}>", メッセージID.ヘルプ_言語, Consts.言語名.日本語);
            V_追加_行(l_文, $"{Consts.引数キー.ログ水準} <{Consts.ログ水準名.最小}|{Consts.ログ水準名.標準}|{Consts.ログ水準名.詳細}>", メッセージID.ヘルプ_ログ水準, Consts.ログ水準名.標準, Consts.ログファイル名);
            V_追加_行(l_文, Consts.引数キー.バージョン, メッセージID.ヘルプ_バージョン);
            V_追加_行(l_文, Consts.引数キー.ヘルプ, メッセージID.ヘルプ_ヘルプ);
            return l_文.ToString();
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 節の見出しを 1 行足す
        /// </summary>
        /// <param name="p_文">組み立て中のヘルプ</param>
        /// <param name="p_見出し">見出しの文言</param>
        private static void V_追加_節(StringBuilder p_文, メッセージID p_見出し)
        {
            _ = p_文.AppendLine().AppendLine(Messages.Get_文言(p_見出し));
        }

        /// <summary>
        /// オプション 1 つぶんの説明を足す
        /// </summary>
        /// <param name="p_文">組み立て中のヘルプ</param>
        /// <param name="p_オプション">オプションの綴り</param>
        /// <param name="p_説明">説明の文言</param>
        /// <param name="p_引数">説明へ埋め込む値</param>
        private static void V_追加_行(StringBuilder p_文, string p_オプション, メッセージID p_説明, params object?[] p_引数)
        {
            var l_説明 = Messages.Get_文言(p_説明, p_引数);
            _ = p_オプション.Length < C_説明の開始桁 ? p_文.AppendLine(p_オプション.PadRight(C_説明の開始桁) + l_説明) : p_文.AppendLine(p_オプション).AppendLine(new string(' ', C_説明の開始桁) + l_説明);
        }

        #endregion
    }
}
