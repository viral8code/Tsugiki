using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 書き出す配列の上に、リードの始まり (5' 端) を鎖ごとに数える
    /// </summary>
    /// <remarks>
    /// リードの先頭の錨の長さの塩基が、配列の上で 1 か所にしか出ないときだけ数える。
    /// 環は 1 周の本体として、継ぎ目を跨ぐ錨も置く。線状の配列は、錨が配列の中に収まる位置だけに置く。
    /// 始まりの数は、端の積み上がり (形の判定) と、間引く前の深さ (末端反復と混入の判定) の両方に使う。
    /// 間引いたリードでは深さが目標へ揃ってしまうので、元のリードで数える。
    /// </remarks>
    internal static class ReadStartCounter
    {
        #region 定数

        /// <summary>
        /// リードの始まりを配列の上に置くのに使う配列の長さの上限 (1 つの ulong に収まる長さ)
        /// </summary>
        public const int C_錨の長さの上限 = 31;

        /// <summary>
        /// 錨が一意に決まらないことを表す値
        /// </summary>
        private const long C_一意でない = -1L;

        /// <summary>
        /// 置き場所の値で、配列の番号を置くビット位置
        /// </summary>
        private const int C_番号のビット位置 = 32;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の上に、リードの始まりを鎖ごとに数える
        /// </summary>
        /// <param name="p_配列群">配列 (環なら 1 周の本体、重なりなし)</param>
        /// <param name="p_Is環">配列ごとの、環か</param>
        /// <param name="p_錨の長さ">リードの先頭から見る長さ</param>
        /// <param name="p_パス群">リードのファイル</param>
        /// <returns>配列ごとの数え上げ</returns>
        public static List<リードの始まり> Get_リードの始まり(IReadOnlyList<string> p_配列群, IReadOnlyList<bool> p_Is環, int p_錨の長さ, IEnumerable<string> p_パス群)
        {
            var l_錨 = Get_錨の表(p_配列群, p_Is環, p_錨の長さ);
            var l_結果 = p_配列群.Select(static x => new リードの始まり(new long[x.Length], new long[x.Length], new bool[x.Length])).ToList();
            foreach (var l_値 in l_錨.Values)
            {
                if (l_値 != C_一意でない && (l_値 & 1L) == 0L)
                {
                    l_結果[(int)(l_値 >> C_番号のビット位置)].A_Is錨を置ける[(int)((l_値 & 0xFFFFFFFFL) >> 1)] = true;
                }
            }

            foreach (var l_配列 in FastqReader.Get_生リード列([.. p_パス群]))
            {
                if (l_配列.Length < p_錨の長さ || Get_詰めた値(l_配列, 0, p_錨の長さ) is not { } l_値 || !l_錨.TryGetValue(l_値, out var l_置き場所) || l_置き場所 == C_一意でない)
                {
                    continue;
                }

                var l_番号 = (int)(l_置き場所 >> C_番号のビット位置);
                var l_位置 = (int)((l_置き場所 & 0xFFFFFFFFL) >> 1);
                if ((l_置き場所 & 1L) == 0L)
                {
                    l_結果[l_番号].A_順鎖[l_位置]++;
                }
                else
                {
                    var l_長さ = p_配列群[l_番号].Length;
                    l_結果[l_番号].A_逆鎖[(l_位置 + p_錨の長さ - 1) % l_長さ]++;
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 錨の長さの塩基を 2 ビットずつ詰めた値にする (A/C/G/T 以外を含めば null)
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <param name="p_開始">開始位置</param>
        /// <param name="p_長さ">錨の長さ</param>
        /// <returns>詰めた値</returns>
        public static ulong? Get_詰めた値(ReadOnlySpan<char> p_配列, int p_開始, int p_長さ)
        {
            var l_値 = 0UL;
            for (var l_位置 = p_開始; l_位置 < p_開始 + p_長さ; l_位置++)
            {
                var l_ID = Util.Get_塩基ID(p_配列[l_位置]);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    return null;
                }

                l_値 = (l_値 << 2) | (uint)(l_ID - 1);
            }

            return l_値;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列群の両鎖の錨を表にする
        /// </summary>
        /// <param name="p_配列群">配列</param>
        /// <param name="p_Is環">配列ごとの、環か</param>
        /// <param name="p_錨の長さ">錨の長さ</param>
        /// <returns>錨の値から、配列の番号・位置・鎖を詰めた値 (一意でなければ C_一意でない)</returns>
        private static Dictionary<ulong, long> Get_錨の表(IReadOnlyList<string> p_配列群, IReadOnlyList<bool> p_Is環, int p_錨の長さ)
        {
            var l_錨 = new Dictionary<ulong, long>(KmerComparer.S_共通);
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                var l_配列 = p_配列群[l_番号];
                var l_読む配列 = p_Is環[l_番号] ? l_配列 + l_配列[..Math.Min(l_配列.Length, p_錨の長さ - 1)] : l_配列;
                var l_逆 = Util.V_逆相補(l_読む配列);
                var l_置ける数 = p_Is環[l_番号] ? l_配列.Length : l_配列.Length - p_錨の長さ + 1;
                for (var l_位置 = 0; l_位置 < l_置ける数; l_位置++)
                {
                    V_登録_錨(l_錨, Get_詰めた値(l_読む配列, l_位置, p_錨の長さ), ((long)l_番号 << C_番号のビット位置) | ((long)l_位置 << 1));
                    V_登録_錨(l_錨, Get_詰めた値(l_逆, l_読む配列.Length - p_錨の長さ - l_位置, p_錨の長さ), ((long)l_番号 << C_番号のビット位置) | ((long)l_位置 << 1) | 1L);
                }
            }

            return l_錨;
        }

        /// <summary>
        /// 錨を登録する (同じ値が別の場所にも出たら一意でないと記す)
        /// </summary>
        /// <param name="p_錨">錨の表</param>
        /// <param name="p_値">詰めた値、A/C/G/T 以外を含めば null</param>
        /// <param name="p_置き場所">配列の番号・位置・鎖を詰めた値</param>
        private static void V_登録_錨(Dictionary<ulong, long> p_錨, ulong? p_値, long p_置き場所)
        {
            if (p_値 is not { } l_値)
            {
                return;
            }

            p_錨[l_値] = p_錨.TryGetValue(l_値, out var l_既存) && l_既存 != p_置き場所 ? C_一意でない : p_置き場所;
        }

        #endregion
    }
}
