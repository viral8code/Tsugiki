using Tsugiki.Commons;
using Tsugiki.Models.Foundation;

namespace Tsugiki.IO
{
    /// <summary>
    /// リードファイルの先頭を標本抽出して、アダプターの読み抜け (挿入断片がリードより短く、アダプターまで読んだリード) の割合を調べる
    /// </summary>
    /// <remarks>
    /// 読み抜けの多いリードをそのまま組むと、アダプターの k-mer が本道を枝だらけにして、ほとんど組めない
    /// (phi6 の SRR9030131 では、標本のほぼすべてのリードに Nextera のアダプターがあり、phi6 の配列が 1 本も組めなかった)。
    /// ペアエンドのライブラリは AdapterTrimmer がこの割合で切るかを決める。切らないライブラリ (シングルエンド・-at off) で
    /// 割合が C_警告する割合 以上なら、先に切るよう警告する。
    /// </remarks>
    internal static class AdapterSniffer
    {
        #region 定数

        /// <summary>
        /// 調べるアダプターの頭 (Nextera と TruSeq)
        /// </summary>
        public static readonly (string A_名前, string A_配列)[] C_アダプター群 = [("Nextera", "CTGTCTCTTATACACATCT"), ("TruSeq", "AGATCGGAAGAGC")];

        /// <summary>
        /// 警告するアダプターを含むリードの割合
        /// </summary>
        public const double C_警告する割合 = 0.1D;

        /// <summary>
        /// 標本のリード数
        /// </summary>
        public const int C_標本数 = 20_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// アダプターの読み抜けが多ければ警告する
        /// </summary>
        /// <param name="p_ファイルパス">リードのファイル</param>
        public static void V_警告_読み抜け(string p_ファイルパス)
        {
            if (string.IsNullOrWhiteSpace(p_ファイルパス))
            {
                return;
            }

            var (l_名前, l_割合) = Get_読み抜けの割合(p_ファイルパス);
            if (l_割合 >= C_警告する割合)
            {
                Logger.V_出力(メッセージID.アダプターの読み抜け, Path.GetFileName(p_ファイルパス), l_割合 * 100D, l_名前);
            }
        }

        /// <summary>
        /// ファイルの先頭の標本のうち、アダプターを含むリードの割合 (最も多いアダプターで数える)
        /// </summary>
        /// <param name="p_ファイルパス">リードのファイル</param>
        /// <returns>最も多いアダプターの名前と、それを含むリードの割合</returns>
        public static (string A_名前, double A_割合) Get_読み抜けの割合(string p_ファイルパス)
        {
            // 塩基列の控えは全体を読み切る前提なので使わず、先頭だけを読む
            List<string> l_標本 = [];
            using (var l_読み込み = new FastqReader(p_ファイルパス))
            {
                while (l_標本.Count < C_標本数 && l_読み込み.Has続き())
                {
                    l_標本.Add(l_読み込み.Get_次のリード_軽量().A_生リード!);
                }
            }

            return Get_読み抜けの割合(l_標本);
        }

        /// <summary>
        /// リードのうち、アダプターを含むものの割合 (最も多いアダプターで数える)
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <returns>最も多いアダプターの名前と、それを含むリードの割合</returns>
        public static (string A_名前, double A_割合) Get_読み抜けの割合(IEnumerable<string> p_リード群)
        {
            var l_数 = new long[C_アダプター群.Length];
            var l_総数 = 0L;
            foreach (var l_リード in p_リード群)
            {
                l_総数++;
                for (var l_番号 = 0; l_番号 < C_アダプター群.Length; l_番号++)
                {
                    if (l_リード.Contains(C_アダプター群[l_番号].A_配列, StringComparison.Ordinal))
                    {
                        l_数[l_番号]++;
                    }
                }
            }

            if (l_総数 == 0)
            {
                return (string.Empty, 0D);
            }

            var l_最多 = Array.IndexOf(l_数, l_数.Max());
            return (C_アダプター群[l_最多].A_名前, (double)l_数[l_最多] / l_総数);
        }

        #endregion
    }
}
