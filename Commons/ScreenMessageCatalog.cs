using System.Globalization;
using Tsugiki.Models.Foundation;

namespace Tsugiki.Commons
{
    /// <summary>
    /// 標準の画面に出す文言を、全量の文言から絞る
    /// </summary>
    internal static class ScreenMessageCatalog
    {
        #region 定数

        /// <summary>
        /// 標準の画面には出さない文言
        /// </summary>
        private static readonly HashSet<メッセージID> C_詳細だけのID群 =
        [
            メッセージID.kmerカットオフ適用,
            メッセージID.タイムスタンプ,
            メッセージID.kmerヒストグラム,
            メッセージID.kmerカットオフ_谷が不明,
            メッセージID.スペクトルの谷が不明,
            メッセージID.スペクトルの谷とピーク,
            メッセージID.リード2の読込開始,
            メッセージID.リード1の読込開始,
            メッセージID.単一リードの読込開始,
            メッセージID.リード読込完了,
            メッセージID.分岐のない閉路,
            メッセージID.泡を潰した,
            メッセージID.先端を刈った,
            メッセージID.折り返しを刈った,
            メッセージID.折り返しの数,
            メッセージID.少数派を別に残した,
            メッセージID.変異の泡を切った,
            メッセージID.少数派の下限,
            メッセージID.少数派の下限_拾い直す,
            メッセージID.少数側を拾い直した,
            メッセージID.少数派の断片を移した,
            メッセージID.控えを絞った,
            メッセージID.深さの隙間を埋めた,
            メッセージID.渡りの枝を刈った,
            メッセージID.リードで繋いだ,
            メッセージID.環状と判定,
            メッセージID.末端反復と判定,
            メッセージID.末端で切った,
            メッセージID.両端で線状と判定,
            メッセージID.環の判定保留,
            メッセージID.八の字を分けた,
            メッセージID.継ぎ目に枝があり保留,
            メッセージID.端の消えるライブラリで保留,
            メッセージID.Tn5のライブラリ,
            メッセージID.末端反復を深さで判定,
            メッセージID.混入の疑い,
            メッセージID.混入の判定を見送った,
            メッセージID.本体グループ,
            メッセージID.本体グループが多すぎる,
            メッセージID.Unitigを書き出した,
        ];

        /// <summary>
        /// 0 件なら行ごと出さないだけで、文言は短くしないものと、その引数の番号
        /// </summary>
        private static readonly Dictionary<メッセージID, int> C_0件なら出さないID群 = new()
        {
        };

        /// <summary>
        /// 短くした文言 (日本語)
        /// </summary>
        private static readonly Dictionary<メッセージID, 画面の文言> C_辞書_日本語 = new()
        {
            [メッセージID.kmerカットオフ_混合モデル] = new("[Info] k-mer カットオフ: {0}", [], []),
            [メッセージID.kmerカットオフ_スペクトル] = new("[Info] k-mer カットオフ: {0}", [], []),
        };

        /// <summary>
        /// 短くした文言 (英語)
        /// </summary>
        private static readonly Dictionary<メッセージID, 画面の文言> C_辞書_英語 = new()
        {
            [メッセージID.kmerカットオフ_混合モデル] = new("[Info] k-mer cutoff: {0}", [], []),
            [メッセージID.kmerカットオフ_スペクトル] = new("[Info] k-mer cutoff: {0}", [], []),
        };

        /// <summary>
        /// 短くした文言 (中国語)
        /// </summary>
        private static readonly Dictionary<メッセージID, 画面の文言> C_辞書_中国語 = new()
        {
            [メッセージID.kmerカットオフ_混合モデル] = new("[Info] k-mer 截断值: {0}", [], []),
            [メッセージID.kmerカットオフ_スペクトル] = new("[Info] k-mer 截断值: {0}", [], []),
        };

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 標準の画面に出す文を返す
        /// </summary>
        /// <param name="p_言語"></param>
        /// <param name="p_ID"></param>
        /// <param name="p_引数">全量の文言に差し込んだ引数</param>
        /// <param name="p_全文">全量の文言</param>
        /// <returns>画面に出さないなら null</returns>
        public static string? Get_画面の文(言語 p_言語, メッセージID p_ID, object?[] p_引数, string p_全文)
        {
            if (C_詳細だけのID群.Contains(p_ID))
            {
                return null;
            }

            if (C_0件なら出さないID群.TryGetValue(p_ID, out var l_番号))
            {
                return Is零(p_引数[l_番号]) ? null : p_全文;
            }

            var l_辞書 = p_言語 switch
            {
                言語.英語 => C_辞書_英語,
                言語.中国語 => C_辞書_中国語,
                _ => C_辞書_日本語,
            };
            if (!l_辞書.TryGetValue(p_ID, out var l_文言))
            {
                return p_全文;
            }

            if (l_文言.A_主な引数群.Length > 0 && l_文言.A_主な引数群.All(x => Is零(p_引数[x])))
            {
                return null;
            }

            var l_見出し = string.Format(CultureInfo.InvariantCulture, l_文言.A_見出し, p_引数);
            var l_内訳 = l_文言.A_内訳群
                .Where(x => !Is零(p_引数[x.A_引数]))
                .Select(x => string.Format(CultureInfo.InvariantCulture, x.A_書式, p_引数))
                .ToList();
            var l_区切り = p_言語 switch
            {
                言語.英語 => Consts.画面の内訳の区切り.英語,
                言語.中国語 => Consts.画面の内訳の区切り.中国語,
                _ => Consts.画面の内訳の区切り.日本語,
            };
            return l_内訳.Count == 0 ? l_見出し : l_見出し + Environment.NewLine + Consts.画面の内訳の字下げ + string.Join(l_区切り, l_内訳);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 件数の引数が 0 か
        /// </summary>
        /// <param name="p_引数"></param>
        /// <returns></returns>
        private static bool Is零(object? p_引数)
        {
            return Convert.ToString(p_引数, CultureInfo.InvariantCulture) == "0";
        }

        #endregion
    }
}
