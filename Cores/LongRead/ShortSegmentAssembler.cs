using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 組み上げた配列で説明できない短いリードから、短い分節を組む
    /// </summary>
    /// <remarks>
    /// 長いリードだけで組むと、リードの長さの下限より短い分節 (A 型インフルエンザの分節 8 など) が出ない。
    /// 短いリードを初めから混ぜると、長いリードで組めている配列まで変わるので、先に組んだ配列に当たらない分だけを後から組む。
    /// 宿主の断片などを足さないように、先に組んだ配列に近い深さのものだけを返す。
    /// </remarks>
    internal static class ShortSegmentAssembler
    {
        #region 定数

        /// <summary>
        /// 足す配列の長さの下限
        /// </summary>
        private const int C_配列の長さの下限 = 500;

        /// <summary>
        /// 足すのに要る、いちばん深い配列に対する相対深さの下限
        /// </summary>
        private const double C_相対深さの下限 = 0.2D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 後ろに足す短い分節
        /// </summary>
        /// <param name="p_配列群">先に組み上げた配列</param>
        /// <param name="p_集まり">先の組み立てに使ったリード</param>
        /// <param name="p_長い割合">先の組み立てに使ったリードの、条件に合うリードに対する塩基の割合</param>
        /// <param name="p_短いリード群">先の組み立てに使っていない短いリード</param>
        /// <param name="p_短い割合">短いリードの、条件に合うリードに対する塩基の割合</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>足す配列 (深さと長さの大きい順)</returns>
        public static List<形を決めた配列> Get_足す配列群(IReadOnlyList<形を決めた配列> p_配列群, LongReadSet p_集まり, double p_長い割合, List<byte[]> p_短いリード群, double p_短い割合, int p_スレッド数)
        {
            if (p_短いリード群.Count == 0)
            {
                return [];
            }

            var l_残り = Get_説明できないリード群(p_配列群, p_短いリード群, p_スレッド数);
            if (l_残り.Count == 0)
            {
                return [];
            }

            var l_残りの集まり = new LongReadSet(l_残り, p_スレッド数) { A_Is継ぎ目で切る = p_集まり.A_Is継ぎ目で切る };
            var l_組んだ = LongReadAssembler.Get_組み上げた配列群(l_残りの集まり, C_配列の長さの下限)
                .Select(x => (A_配列: x, A_深さ: Get_平均の深さ(l_残りの集まり, x) / p_短い割合)).ToList();
            if (l_組んだ.Count == 0)
            {
                return [];
            }

            var l_本体の深さ = p_配列群.Where(static x => x.A_少数側 is null).Select(x => Get_平均の深さ(p_集まり, x) / p_長い割合)
                .DefaultIfEmpty(l_組んだ.Select(static x => x.A_深さ).DefaultIfEmpty(1D).Max()).Max();
            var l_番号 = p_配列群.Select(static x => x.A_混入?.A_成分番号 ?? 0).DefaultIfEmpty(0).Max();
            List<形を決めた配列> l_結果 = [];
            foreach (var (l_配列, l_深さ) in l_組んだ.Where(x => x.A_深さ >= C_相対深さの下限 * l_本体の深さ))
            {
                l_番号++;
                l_結果.Add(l_配列 with { A_混入 = new 混入の判定(l_番号, l_深さ / l_本体の深さ, false, true) });
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 組み上げた配列に当たらない短いリード {l_残り.Count:N0} 本 ({p_短いリード群.Count:N0} 本のうち) から {l_組んだ.Count} 本を組み、本体の深さの {C_相対深さの下限} 倍以上の {l_結果.Count} 本を足した"));
            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// どの配列にも半分以上は当たらないリード
        /// </summary>
        /// <param name="p_配列群">先に組み上げた配列</param>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>残ったリード (元の並び順)</returns>
        private static List<byte[]> Get_説明できないリード群(IReadOnlyList<形を決めた配列> p_配列群, List<byte[]> p_リード群, int p_スレッド数)
        {
            var l_集まり = new LongReadSet(p_リード群, p_スレッド数);
            var l_説明済み = new bool[p_リード群.Count];
            foreach (var l_配列 in p_配列群)
            {
                LongReadAssembler.V_説明済みにする(l_集まり, LongSequence.Get_符号列(l_配列.A_配列), l_配列.A_形 == 配列の形.環状, l_説明済み);
            }

            return [.. p_リード群.Where((_, x) => !l_説明済み[x])];
        }

        /// <summary>
        /// 配列に当たるリードの平均の深さ
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">配列</param>
        /// <returns>深さ</returns>
        private static double Get_平均の深さ(LongReadSet p_集まり, 形を決めた配列 p_配列)
        {
            var l_対象 = LongReadAssembler.Get_当てる対象(LongSequence.Get_符号列(p_配列.A_配列), p_配列.A_形 == 配列の形.環状);
            return p_集まり.Get_当たり群(l_対象).SelectMany(LongReadAssembler.Get_主な当たり).Sum(static x => (long)(x.A_対象終了 - x.A_対象開始)) / (double)p_配列.A_配列.Length;
        }

        #endregion
    }
}
