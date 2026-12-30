using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 少数の配列の深さ (k-mer の出現回数の中央値) を、間引く前の元のリードで数え直す
    /// </summary>
    /// <remarks>
    /// 間引きはリードの k-mer の中央値で残すリードを選ぶので、浅い所では誤りを含むリードが残りやすく、
    /// 間引いた後の索引では、誤りの枝と本道の深さの比が本来より 1 に近づく (slur09 のホモポリマーの泡で 0.38 が 0.76 になった)。
    /// 枝や泡を消すかどうかを深さの比で決めるときは、候補の k-mer だけを元のリードで数え直す。
    /// 鎖ごとにも数える。GGC の後やホモポリマーの後の読み誤りは片方の鎖のリードにだけ出るので、本物の違い (両鎖に出る) と見分けられる。
    /// 元のリードを渡さなければ、索引の出現回数を使う (鎖ごとの値は分からない)。
    /// </remarks>
    internal sealed class OriginalDepthMeter
    {
        #region 内部変数

        /// <summary>
        /// 信頼できる k-mer 集合
        /// </summary>
        private readonly TrustedKmerIndex _索引;

        /// <summary>
        /// 元のリードのファイル (なければ索引の出現回数を使う)
        /// </summary>
        private readonly string[] _パス群;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 深さの測り方を決める
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_パス群">元のリードのファイル (空なら索引の出現回数を使う)</param>
        public OriginalDepthMeter(TrustedKmerIndex p_索引, IEnumerable<string> p_パス群)
        {
            this._索引 = p_索引;
            this._パス群 = [.. p_パス群];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列ごとの深さを測る
        /// </summary>
        /// <param name="p_配列群">配列 (k 以上の長さ)</param>
        /// <returns>配列ごとの、k-mer の出現回数の中央値 (鎖ごとの値は、リードで数えたときだけ)</returns>
        public 鎖ごとの深さ[] Get_深さ群(IReadOnlyList<string> p_配列群)
        {
            if (this._パス群.Length == 0 || p_配列群.Count == 0)
            {
                return [.. p_配列群.Select(x => new 鎖ごとの深さ(TipClipper.Get_深さ(this._索引, x, x.Length), null, null))];
            }

            var l_k長 = this._索引.A_k長;
            var (l_番号, l_順の回数, l_逆の回数) = KmerOccurrenceCounter.Get_回数(p_配列群, l_k長, FastqReader.Get_生リードの束(this._パス群, KmerOccurrenceCounter.C_まとめる数), Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数));
            return [.. p_配列群.Select(x => Get_鎖ごとの深さ(x, l_k長, l_番号, l_順の回数, l_逆の回数))];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の k-mer の出現回数の中央値を、両鎖の合計と、配列の向きで見た鎖ごとに求める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_番号">正規向きの k-mer → 番号</param>
        /// <param name="p_順の回数">番号ごとの、正規向きで読んだ回数</param>
        /// <param name="p_逆の回数">番号ごとの、逆相補で読んだ回数</param>
        /// <returns>鎖ごとの深さ</returns>
        private static 鎖ごとの深さ Get_鎖ごとの深さ(string p_配列, int p_k長, Dictionary<string, int> p_番号, long[] p_順の回数, long[] p_逆の回数)
        {
            List<long> l_合計 = [];
            List<long> l_順 = [];
            List<long> l_逆 = [];
            for (var l_位置 = 0; l_位置 + p_k長 <= p_配列.Length; l_位置++)
            {
                var l_kmer = p_配列.Substring(l_位置, p_k長);
                var l_正規 = UnitigBuilder.Get_正規向き(l_kmer);
                var l_番号 = p_番号[l_正規];
                var l_Is同じ向き = string.Equals(l_kmer, l_正規, StringComparison.Ordinal);
                var (l_こちら, l_向こう) = l_Is同じ向き ? (p_順の回数[l_番号], p_逆の回数[l_番号]) : (p_逆の回数[l_番号], p_順の回数[l_番号]);
                l_合計.Add(l_こちら + l_向こう);
                l_順.Add(l_こちら);
                l_逆.Add(l_向こう);
            }

            return new 鎖ごとの深さ(Get_中央値(l_合計), Get_中央値(l_順), Get_中央値(l_逆));
        }

        /// <summary>
        /// 中央値
        /// </summary>
        /// <param name="p_値群">値</param>
        /// <returns>中央値 (値がなければ 0)</returns>
        private static double Get_中央値(List<long> p_値群)
        {
            if (p_値群.Count == 0)
            {
                return 0D;
            }

            p_値群.Sort();
            return p_値群[p_値群.Count / 2];
        }

        #endregion
    }
}
