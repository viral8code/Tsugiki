using Tsugiki.Commons;
using Tsugiki.Models.Foundation;

namespace Tsugiki.Utilities
{
    /// <summary>
    /// k-mer スペクトルから k-mer カットオフ (-kc) を自動選択する
    /// </summary>
    internal static class KmerCutoffSelector
    {
        #region 定数

        /// <summary>
        /// 項目 unknown  non monotonic posterior
        /// </summary>
        private const string C_項目_unknown__non_monotonic_posterior = "unknown (non-monotonic posterior)";

        /// <summary>
        /// 混合モデルのカットオフに対して、スペクトルの谷がこの倍率を超えたら谷を採る
        /// </summary>
        private const ulong C_谷を採る倍率 = 2UL;

        /// <summary>
        /// 谷へ引き上げるときの上限を、単一コピーの山の出現回数のこの分の 1 にする
        /// </summary>
        public const ulong C_引き上げの上限の分母 = 4UL;

        /// <summary>
        /// 1 回しか出ない k-mer の種類数が推定ゲノムサイズのこの割合 (%) 未満なら、切り分ける誤りの群れがないとみなす
        /// </summary>
        public const int C_誤りの群れとみなす割合 = 5;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 1 回しか出ない k-mer がほとんどない (誤りの群れがない) とき、カットオフを下限まで下げる
        /// </summary>
        /// <param name="p_ヒストグラム">出現回数ごとの k-mer 種類数 (門で落とした分は 1 回に含む)</param>
        /// <param name="p_カットオフ">スペクトルから決めたカットオフ</param>
        /// <returns>採用するカットオフ</returns>
        /// <remarks>
        /// 誤りのほとんどないデータでは、混合モデルの誤りの成分がゲノム由来の山の裾を呑み込み、カットオフが山の中ほどまで上がる。
        /// すると線状ゲノムの両端や浅い所の k-mer まで落ちて unitig が切れる。
        /// 誤りがあれば 1 回しか出ない k-mer はゲノムサイズよりずっと多いので、それが少ないときは誤りの群れがないと判断できる。
        /// </remarks>
        public static ulong Get_誤りの群れがないときのカットオフ(IReadOnlyDictionary<ulong, long> p_ヒストグラム, ulong p_カットオフ)
        {
            if (p_カットオフ <= KmerHistogram.C_推奨カットオフの下限 || KmerHistogram.Get_解析結果(p_ヒストグラム) is not { } l_解析)
            {
                return p_カットオフ;
            }

            var l_1回の種類数 = p_ヒストグラム.GetValueOrDefault(1UL, 0L);
            return l_1回の種類数 * 100L < l_解析.A_推定ゲノムサイズ * C_誤りの群れとみなす割合 ? KmerHistogram.C_推奨カットオフの下限 : p_カットオフ;
        }

        /// <summary>
        /// 混合モデルのカットオフを、スペクトルの谷と明確に食い違うときだけ谷へ引き上げる (山の出現回数の 1/4 を超えては上げない)
        /// </summary>
        /// <remarks>
        /// 谷は全体の形から決まるので、深さにむらのあるゲノムでは、浅い所の本物の k-mer まで谷より下に入る。
        /// ウイルスの実データ (T4、深さの過分散が大きい) では谷が山の半分近くに来て、本物の k-mer が落ちて unitig が切れた。
        /// 読み誤りの短い枝は枝刈りで消えるので、引き上げは山の 1/4 で止める。
        /// </remarks>
        /// <param name="p_モデルのカットオフ"></param>
        /// <param name="p_谷">スペクトルの谷、求められなければ null</param>
        /// <param name="p_山">単一コピーの山の出現回数、求められなければ null (上限を設けない)</param>
        /// <returns>採用するカットオフ</returns>
        public static ulong Get_谷で補正したカットオフ(ulong p_モデルのカットオフ, ulong? p_谷, ulong? p_山 = null)
        {
            if (p_谷 is not { } l_谷 || l_谷 <= p_モデルのカットオフ * C_谷を採る倍率)
            {
                return p_モデルのカットオフ;
            }

            var l_上限 = p_山 is { } l_山 ? l_山 / C_引き上げの上限の分母 : ulong.MaxValue;
            return Math.Max(p_モデルのカットオフ, Math.Min(l_谷, l_上限));
        }

        /// <summary>
        /// -kc が未指定の場合に限り、スペクトルから求めた値を適用する
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_kmerインデックス"></param>
        public static void V_解決_kmerカットオフ(Parameters p_引数, TrustedKmerIndex p_kmerインデックス)
        {
            ConfigurationManager.A_スペクトルモデル = null;
            if (p_引数.A_Iskmerカットオフ明示指定)
            {
                return;
            }

            var l_ヒストグラム = p_kmerインデックス.Get_出現回数ヒストグラム();
            if (KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム) is { } l_混合モデル)
            {
                ConfigurationManager.A_スペクトルモデル = l_混合モデル;
                var l_スペクトル = KmerHistogram.Get_解析結果(l_ヒストグラム);
                var l_谷で補正 = Get_谷で補正したカットオフ(l_混合モデル.A_カットオフ, l_スペクトル?.A_谷, l_スペクトル?.A_ピーク出現回数);
                var l_カットオフ = Get_誤りの群れがないときのカットオフ(l_ヒストグラム, l_谷で補正);
                if (l_カットオフ != p_引数.A_kmerカットオフ)
                {
                    p_引数.Set_推定kmerカットオフ(l_カットオフ);
                }

                var l_信頼下限 = l_混合モデル.A_信頼下限 == ulong.MaxValue ? C_項目_unknown__non_monotonic_posterior : l_混合モデル.A_信頼下限.ToString(System.Globalization.CultureInfo.InvariantCulture);
                // 画面には {0} だけが出るので、組み上げに使う値 (谷への引き上げと、誤りが少ないときの引き下げの後) を {0} に置き、混合モデルの切れ目は {5} に添える
                Logger.V_出力(メッセージID.kmerカットオフ_混合モデル, l_カットオフ, l_混合モデル.A_単一コピー平均, l_信頼下限, l_混合モデル.A_過分散, l_混合モデル.A_反復回数, l_混合モデル.A_カットオフ);
                if (l_カットオフ != l_谷で補正)
                {
                    Logger.V_出力(メッセージID.kmerカットオフ_誤りが少ない, l_ヒストグラム.GetValueOrDefault(1UL, 0L), C_誤りの群れとみなす割合, l_カットオフ);
                }
                else if (l_カットオフ != l_混合モデル.A_カットオフ)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] k-mer cutoff raised from {l_混合モデル.A_カットオフ} toward the spectrum valley: {l_カットオフ} (the mixture model cut far below the valley; the raise stops at a quarter of the single-copy peak)"));
                }

                return;
            }

            if (KmerHistogram.Get_推奨カットオフ(l_ヒストグラム) is not { } l_スペクトルの推奨値)
            {
                Logger.V_出力(メッセージID.kmerカットオフ_谷が不明, p_引数.A_kmerカットオフ);
                return;
            }

            var l_推奨値 = Get_誤りの群れがないときのカットオフ(l_ヒストグラム, l_スペクトルの推奨値);
            if (l_推奨値 != l_スペクトルの推奨値)
            {
                Logger.V_出力(メッセージID.kmerカットオフ_誤りが少ない, l_ヒストグラム.GetValueOrDefault(1UL, 0L), C_誤りの群れとみなす割合, l_推奨値);
            }

            if (l_推奨値 == p_引数.A_kmerカットオフ)
            {
                return;
            }

            p_引数.Set_推定kmerカットオフ(l_推奨値);
            Logger.V_出力(メッセージID.kmerカットオフ_スペクトル, l_推奨値);
        }

        #endregion
    }
}
