using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.Pipeline
{
    /// <summary>
    /// 組み上げた配列を、すべてを入れた FASTA と、本体だけの FASTA に書き出す
    /// </summary>
    internal static class ContigFileWriter
    {
        #region 公開メソッド

        /// <summary>
        /// 2 つの FASTA を書き出す (番号と見出しは、どちらのファイルでも同じ)
        /// </summary>
        /// <param name="p_配列群">書き出す配列</param>
        /// <param name="p_ディレクトリ">出力先</param>
        /// <returns>すべてを入れた FASTA のパス</returns>
        public static string Get_書き出したパス(IReadOnlyList<形を決めた配列> p_配列群, string p_ディレクトリ)
        {
            var l_パス = Path.Combine(p_ディレクトリ, Consts.Unitigファイル名);
            using var l_全体 = new FastaWriter(l_パス);
            using var l_本体 = new FastaWriter(Path.Combine(p_ディレクトリ, Consts.本体ファイル名));
            foreach (var (l_番号, l_配列) in p_配列群.Index())
            {
                var l_見出し = AssemblyApplication.Get_見出し(l_番号 + 1, l_配列);
                l_全体.V_書き込み(l_見出し, l_配列.A_配列);
                if (Is本体(l_配列))
                {
                    l_本体.V_書き込み(l_見出し, l_配列.A_配列);
                }
            }

            return l_パス;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 本体のファイルに入れるか (混入の疑いは、本物の分節に印が付くことがあるので、印を付けたまま入れる)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>少数派でも、残りのリードから組んだものでもなければ true</returns>
        private static bool Is本体(形を決めた配列 p_配列)
        {
            return p_配列.A_少数側 is null && !p_配列.A_Is残りから組んだ;
        }

        #endregion
    }
}
