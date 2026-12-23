namespace Tsugiki.IO
{
    /// <summary>
    /// タイル状のアンプリコンのプライマーの配列を読む
    /// </summary>
    /// <remarks>
    /// FASTA と、1 行に 1 本で配列の列を持つ表 (PrimalScheme の 7 列の BED、name / pool / seq の TSV など) を読める。
    /// 位置だけの 6 列の BED は、参照ゲノムがないとプライマーの配列が分からないので使えない。
    /// </remarks>
    internal static class PrimerReader
    {
        #region 定数

        /// <summary>
        /// 配列とみなす文字 (あいまいな塩基を含む)
        /// </summary>
        private const string C_塩基の文字 = "ACGTRYSWKMBDHVN";

        /// <summary>
        /// プライマーの配列とみなす長さの下限
        /// </summary>
        private const int C_長さの下限 = 12;

        /// <summary>
        /// 見つからないときのメッセージ
        /// </summary>
        private const string C_配列なしのメッセージ = "No primer sequences found (use FASTA, or a BED/TSV with a sequence column; a BED with positions only cannot be used): ";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// プライマーを読む
        /// </summary>
        /// <param name="p_パス">ファイルのパス (gzip は不可)</param>
        /// <returns>プライマー (名前に LEFT / RIGHT があれば向きを持つ)</returns>
        public static List<プライマー> Get_プライマー群(string p_パス)
        {
            var l_結果 = Get_解釈した行(File.ReadLines(p_パス));
            return l_結果.Count > 0 ? l_結果 : throw new ArgumentException(C_配列なしのメッセージ + p_パス);
        }

        /// <summary>
        /// 行の並びからプライマーを取り出す
        /// </summary>
        /// <param name="p_行群">ファイルの行</param>
        /// <returns>プライマー</returns>
        public static List<プライマー> Get_解釈した行(IEnumerable<string> p_行群)
        {
            List<プライマー> l_結果 = [];
            string? l_名前 = null;
            var l_配列 = new System.Text.StringBuilder();
            void V_足す()
            {
                if (l_名前 is not null && l_配列.Length >= C_長さの下限)
                {
                    l_結果.Add(new プライマー(l_配列.ToString(), Get_向き(l_名前)));
                }

                _ = l_配列.Clear();
            }

            foreach (var l_行 in p_行群.Select(static x => x.Trim()).Where(static x => x.Length > 0 && x[0] != '#'))
            {
                if (l_行[0] == '>')
                {
                    V_足す();
                    l_名前 = l_行[1..];
                    continue;
                }

                if (l_名前 is not null)
                {
                    _ = l_配列.Append(l_行.ToUpperInvariant());
                    continue;
                }

                var l_列群 = l_行.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (l_列群.FirstOrDefault(Is配列) is { } l_列)
                {
                    var l_向きの列 = l_列群.FirstOrDefault(static x => Get_向き(x) != 0) ?? string.Empty;
                    l_結果.Add(new プライマー(l_列.ToUpperInvariant(), Get_向き(l_向きの列)));
                }
            }

            V_足す();
            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 列が塩基の並びか
        /// </summary>
        /// <param name="p_列">列</param>
        /// <returns>塩基の並びなら真</returns>
        private static bool Is配列(string p_列)
        {
            return p_列.Length >= C_長さの下限 && p_列.All(static x => C_塩基の文字.Contains(char.ToUpperInvariant(x)));
        }

        /// <summary>
        /// 名前から向きを読む
        /// </summary>
        /// <param name="p_名前">名前</param>
        /// <returns>LEFT なら 1、RIGHT なら -1、どちらでもなければ 0</returns>
        private static int Get_向き(string p_名前)
        {
            return p_名前.Contains("LEFT", StringComparison.OrdinalIgnoreCase) ? 1 : p_名前.Contains("RIGHT", StringComparison.OrdinalIgnoreCase) ? -1 : 0;
        }

        #endregion
    }

    /// <summary>
    /// プライマー
    /// </summary>
    /// <param name="A_配列">オリゴの配列 (5' から 3'。あいまいな塩基を含むことがある)</param>
    /// <param name="A_向き">ゲノムの順鎖に沿うなら 1 (LEFT)、逆なら -1 (RIGHT)、分からなければ 0</param>
    internal sealed record プライマー(string A_配列, int A_向き);
}
