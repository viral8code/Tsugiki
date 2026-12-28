using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 浅いだけで混入の印が付いた、本物のインフルエンザの分節から印を外す
    /// </summary>
    /// <remarks>
    /// 分節は PCR で増え方が大きく違うので、深さだけでは別の試料からの持ち込みと見分けられない。
    /// 分節が 8 本と決まっていることを使い、足りない分だけを深い順に選ぶ。
    /// </remarks>
    internal static class SegmentRescuer
    {
        #region 定数

        /// <summary>
        /// インフルエンザ A の分節の数
        /// </summary>
        private const int C_分節の数 = 8;

        /// <summary>
        /// 端の共通の配列を探す長さ
        /// </summary>
        private const int C_探す長さ = 50;

        /// <summary>
        /// 端の共通の配列の、違う塩基の上限
        /// </summary>
        private const int C_違いの上限 = 1;

        /// <summary>
        /// 印を外す相対深さの下限 (これより浅いものは、ほかの試料からの持ち込みと見分けられない)
        /// </summary>
        private const double C_相対深さの下限 = 0.02D;

        /// <summary>
        /// 同じ分節の別の型とみなす、並ぶ長さの割合
        /// </summary>
        private const double C_似ている割合 = 0.3D;

        /// <summary>
        /// 片方の端の共通の配列
        /// </summary>
        private static readonly string[] S_始まり = ["AGCAAAAGCAGG", "AGCGAAAGCAGG"];

        /// <summary>
        /// もう片方の端の共通の配列 (外側から内側へ読んだ形)
        /// </summary>
        private static readonly string[] S_終わり = ["AGTAGAAACAAGG"];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 足りない分節の印を外した配列
        /// </summary>
        /// <param name="p_配列群">端の余分を除いた配列</param>
        /// <returns>順を保った配列 (外すものがなければ元のまま)</returns>
        public static List<形を決めた配列> Get_印を外した配列群(IReadOnlyList<形を決めた配列> p_配列群)
        {
            List<形を決めた配列> l_結果 = [.. p_配列群];
            var l_分節群 = Enumerable.Range(0, l_結果.Count)
                .Where(x => l_結果[x].A_少数側 is null && l_結果[x].A_混入 is { A_相対深さ: not null } && Is分節(l_結果[x]))
                .OrderByDescending(x => l_結果[x].A_混入!.A_相対深さ)
                .ToList();
            var l_数 = l_分節群.Count(x => !l_結果[x].A_混入!.A_Is混入の疑い);
            List<byte[]> l_深い分節群 = [];
            foreach (var l_番号 in l_分節群)
            {
                var l_符号列 = LongSequence.Get_符号列(l_結果[l_番号].A_配列);
                var l_混入 = l_結果[l_番号].A_混入!;
                if (l_混入.A_Is混入の疑い && l_数 < C_分節の数 && l_混入.A_相対深さ >= C_相対深さの下限 && !l_深い分節群.Any(x => Is似ている(l_符号列, x)))
                {
                    l_結果[l_番号] = l_結果[l_番号] with { A_混入 = l_混入 with { A_Is混入の疑い = false, A_Is本体グループ = true } };
                    l_数++;
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 配列 {l_番号 + 1} は両端がインフルエンザの分節の形なので、浅くても混入とみない (相対深さ {l_混入.A_相対深さ:F2})"));
                }

                l_深い分節群.Add(l_符号列);
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 両端に、分節に共通の配列がそろっているか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>そろっていれば true</returns>
        private static bool Is分節(形を決めた配列 p_配列)
        {
            if (p_配列.A_形 is 配列の形.環状 || p_配列.A_配列.Length < 2 * C_探す長さ)
            {
                return false;
            }

            var l_左 = p_配列.A_配列[..C_探す長さ];
            var l_右 = LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列.A_配列[^C_探す長さ..])));
            return (Isある(l_左, S_始まり) && Isある(l_右, S_終わり)) || (Isある(l_左, S_終わり) && Isある(l_右, S_始まり));
        }

        /// <summary>
        /// 端の中に、共通の配列のどれかがあるか
        /// </summary>
        /// <param name="p_端">外側から内側へ読んだ端</param>
        /// <param name="p_目印群">共通の配列</param>
        /// <returns>あれば true</returns>
        private static bool Isある(string p_端, string[] p_目印群)
        {
            return p_目印群.Any(x => Enumerable.Range(0, p_端.Length - x.Length + 1).Any(y => x.Index().Count(z => p_端[y + z.Index] != z.Item) <= C_違いの上限));
        }

        /// <summary>
        /// 配列の決まった割合より長く、より深い分節と並ぶか
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_深い分節">より深い分節</param>
        /// <returns>並べば true</returns>
        private static bool Is似ている(byte[] p_配列, byte[] p_深い分節)
        {
            var l_当たり群 = new MinimizerIndex(p_深い分節).Get_当たり群(0, Minimizer.Get_目印群(p_配列), p_配列.Length);
            return LongReadAssembler.Get_主な当たり(l_当たり群).Sum(static x => x.A_リード終了 - x.A_リード開始) >= C_似ている割合 * p_配列.Length;
        }

        #endregion
    }
}
