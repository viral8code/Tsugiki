using System.Globalization;
using Tsugiki.Commons;
using Tsugiki.Models.Foundation;

namespace Tsugiki.Utilities
{
    /// <summary>
    /// リード長から k 長を自動選択する
    /// </summary>
    internal static class KmerLengthSelector
    {
        #region 定数

        /// <summary>
        /// 自動選択する k 長のリード長に対する比
        /// </summary>
        private const double C_自動k長のリード長比 = 0.6D;

        /// <summary>
        /// k 長の自動選択に必要な最小リード長
        /// </summary>
        private const int C_自動k長に必要な最小リード長 = 32;

        /// <summary>
        /// リード 1 本から取れる k-mer の数がリード長のこの比に満たなければ、少数派を拾うにはリードが短いとみる
        /// (自動の k はリード長の 0.6 倍なので、切らないリードでは k-mer がリード長の 0.4 倍以上取れ、当たらない。挿入が短くて大きく切ったライブラリだけが当たる)
        /// </summary>
        public const double C_短いリードとみるk_mer数の比 = 0.35D;

        /// <summary>
        /// 短いリードの少数派を拾い直す k 長の下限 (これより小さい k では、ゲノムの中の繰り返しに当たりやすい)
        /// </summary>
        public const int C_短いリードの拾い直しの最小k長 = 31;

        /// <summary>
        /// k がリード長以上のときのメッセージ (引数は指定の名前・k・リード長)
        /// </summary>
        private const string C_kが長すぎるメッセージ = "Specified {0} {1} is not shorter than the observed read length ({2} bp), so no k-mer can be taken from the reads; lower {0}";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// -k 未指定時にリード長から k を決めて適用し、指定されていればリード長より短いかを確かめる
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_リード長"></param>
        public static void V_解決_k長(Parameters p_引数, int? p_リード長)
        {
            if (p_リード長 is not { } l_リード長)
            {
                Logger.V_出力(メッセージID.k自動選択_リード長不明, p_引数.A_k長);
                return;
            }

            if (p_引数.A_Isk長明示指定)
            {
                if (p_引数.A_k長 >= l_リード長)
                {
                    throw new ArgumentException(string.Format(CultureInfo.InvariantCulture, C_kが長すぎるメッセージ, Consts.引数キー.k長, p_引数.A_k長, l_リード長));
                }

                return;
            }

            if (Get_推奨k長(l_リード長) is not { } l_推奨値)
            {
                Logger.V_出力(メッセージID.k自動選択_リード長が短い, l_リード長, p_引数.A_k長);
                return;
            }

            if (l_推奨値 == p_引数.A_k長)
            {
                return;
            }

            p_引数.Set_推定k長(l_推奨値);
            Logger.V_出力(メッセージID.k自動選択, l_推奨値, l_リード長);
        }

        /// <summary>
        /// リードが k に近い長さしかなく、少数派の違いを小さい k で拾い直すなら、その k 長
        /// </summary>
        /// <remarks>
        /// 切った後のリード長の中央値 L に対し、リード 1 本から取れる k-mer の数 (L - k + 1) が L の C_短いリードとみるk_mer数の比 倍に満たないとき、
        /// L に対する推奨 k 長 (C_短いリードの拾い直しの最小k長 以上で k より小さいもの) を返す。
        /// </remarks>
        /// <param name="p_k長">組み上げの k 長</param>
        /// <param name="p_リード長群">ライブラリごとの切った後のリード長の中央値</param>
        /// <returns>拾い直しの k 長 (条件に当たらなければ null)</returns>
        public static int? Get_短いリードの拾い直しのk長(int p_k長, IReadOnlyList<int> p_リード長群)
        {
            // 全ライブラリが短いときだけ (長いライブラリがあれば、その k-mer で少数側は拾える)
            var l_リード長 = p_リード長群.Where(static x => x > 0).DefaultIfEmpty(0).Max();
            if (l_リード長 <= 0 || C_短いリードとみるk_mer数の比 * l_リード長 <= l_リード長 - p_k長 + 1)
            {
                return null;
            }

            return Get_推奨k長(l_リード長) is { } l_推奨値 && l_推奨値 >= C_短いリードの拾い直しの最小k長 && l_推奨値 < p_k長 ? l_推奨値 : null;
        }

        /// <summary>
        /// 細切れになったときに、k を上げて組み直せるか (k とカットオフの指定がなく、リードが十分に長いときだけ)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_リード長">観測したリード長、分からなければ null</param>
        /// <returns>組み直せるなら真</returns>
        public static bool Is上げられる(Parameters p_引数, int? p_リード長)
        {
            return !p_引数.A_Isk長明示指定
                && !p_引数.A_Iskmerカットオフ明示指定
                && !p_引数.A_Isアンプリコン
                && p_引数.A_変異の書き方 == 変異の書き方.通す
                && p_リード長 is { } l_リード長
                && l_リード長 * C_自動k長のリード長比 >= Consts.細切れのときのk長;
        }

        /// <summary>
        /// リード長に対する推奨 k 長
        /// </summary>
        /// <param name="p_リード長"></param>
        /// <returns></returns>
        public static int? Get_推奨k長(int p_リード長)
        {
            if (p_リード長 < C_自動k長に必要な最小リード長)
            {
                return null;
            }

            var l_候補 = (int)(p_リード長 * C_自動k長のリード長比);
            l_候補 = Math.Min(l_候補, Consts.自動k長の上限);
            if (l_候補 % 2 == 0)
            {
                l_候補 -= 1;
            }

            return l_候補;
        }

        #endregion
    }
}
