using System.Diagnostics;
using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.Pipeline
{
    /// <summary>
    /// 書き出した配列のまとめを、実行の最後に知らせる
    /// </summary>
    internal static class ResultReporter
    {
        #region 公開メソッド

        /// <summary>
        /// 本数・長さ・形と、確かめたほうがよいものの数を出す (0 のものは出さない)
        /// </summary>
        /// <param name="p_配列群">書き出した配列</param>
        /// <param name="p_出力パス">書き出した FASTA</param>
        /// <param name="p_代表数">本体が砕けたので別に書いた、代表の配列の数</param>
        public static void V_出力_まとめ(IReadOnlyList<形を決めた配列> p_配列群, string p_出力パス, int p_代表数)
        {
            // 少数派の配列は多数側の一部を言い直したものなので、本数と長さに入れない
            var l_主な配列群 = p_配列群.Where(static x => x.A_少数側 is null).ToList();
            Logger.V_出力(メッセージID.Unitigを書き出した, p_配列群.Count, p_出力パス);
            Logger.V_出力(メッセージID.まとめ_配列, l_主な配列群.Count, l_主な配列群.Sum(static x => (long)x.A_配列.Length), l_主な配列群.Select(static x => x.A_配列.Length).DefaultIfEmpty(0).Max());
            var l_環状 = p_配列群.Count(static x => x.A_形 == 配列の形.環状);
            var l_線状 = p_配列群.Count(static x => x.A_形 is 配列の形.線状 or 配列の形.末端反復);
            var l_保留 = p_配列群.Count(static x => x.A_形 == 配列の形.保留);
            if (l_環状 + l_線状 + l_保留 > 0)
            {
                Logger.V_出力(メッセージID.まとめ_形, l_環状, l_線状, l_保留);
            }

            V_出力_あれば(メッセージID.まとめ_少数派, p_配列群.Count - l_主な配列群.Count);
            V_出力_あれば(メッセージID.まとめ_混入, p_配列群.Count(static x => x.A_混入 is { A_Is混入の疑い: true }));
            V_出力_あれば(メッセージID.まとめ_疑わしい繋ぎ, p_配列群.Sum(static x => x.A_疑わしい繋ぎの位置群.Count));
            V_出力_あれば(メッセージID.まとめ_代表, p_代表数);
            Logger.V_出力(メッセージID.まとめ_出力先, p_出力パス, Consts.ログファイル名);
            using var l_プロセス = Process.GetCurrentProcess();
            Logger.V_出力(メッセージID.まとめ_時間, (DateTime.Now - l_プロセス.StartTime).TotalSeconds);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 つ以上あるときだけ数を出す
        /// </summary>
        /// <param name="p_ID">文言</param>
        /// <param name="p_数">数</param>
        private static void V_出力_あれば(メッセージID p_ID, int p_数)
        {
            if (p_数 > 0)
            {
                Logger.V_出力(p_ID, p_数);
            }
        }

        #endregion
    }
}
