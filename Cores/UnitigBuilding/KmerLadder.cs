using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 浅いデータを、小さい k から順に組むための決まり
    /// </summary>
    /// <remarks>
    /// 深さが数十倍しかないと、組み上げの k の k-mer が 1 回も出ない所や、回数の下限に届かない所があちこちにでき、そのたびに切れる。
    /// 小さい k なら同じリードから k-mer が多く取れて繋がるが、反復で切れる。そこで小さい k で組んだ配列の k-mer を、次の k の索引に足す。
    /// 小さい k では宿主の薄い断片が何万本もできて遅くなるので、どこにも繋がらない短い小片は組む前に捨てる。
    /// それでもウイルスのゲノムより多く残るなら、浅いのは混ざった宿主や細菌なので、段をやめる。
    /// 足すのは、リードの k-mer だけでは行き止まりになる所に限る。株の違いが並ぶ所では、小さい k の配列はリードにない組み合わせの k-mer を持ち、足すと分岐が増えて切れるため。
    /// 足すのは k-mer の索引だけで、深さやまたぐリードを数える段には入れない (組んだ配列をリードの証拠として数えないため)。
    /// </remarks>
    internal static class KmerLadder
    {
        #region 定数

        /// <summary>
        /// 組み上げの k の前に組む k と、その k-mer カットオフ (0 なら自動で決める)
        /// </summary>
        public static readonly (int A_k長, ulong A_カットオフ)[] C_段群 = [(25, 2UL), (45, 0UL)];

        /// <summary>
        /// k-mer の深さの見積りがこれより浅いときだけ働く
        /// </summary>
        public const ulong C_働く深さの上限 = 50UL;

        /// <summary>
        /// 次の k に足す配列と、繋がりのない小片を残す長さの下限 (塩基)
        /// </summary>
        public const int C_残す最短 = 200;

        /// <summary>
        /// 小片を除いたあとに残る k-mer がこれより多ければ、段をやめる (知られている最大級のウイルスゲノム、約 250 万 bp を収める数)
        /// </summary>
        public const int C_残るkmerの上限 = 3_000_000;

        /// <summary>
        /// 書き出す FASTQ の Phred オフセット
        /// </summary>
        public const int C_Phredオフセット = 33;

        /// <summary>
        /// 足す配列に付ける品質の文字 (Phred+33 の 40)
        /// </summary>
        private const char C_品質の文字 = 'I';

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 小さい k から順に組むか (浅く、k とカットオフを自動で決め、多数側を通す書き方で、タイル状のアンプリコンでないとき)
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_深さ">組み上げの k での、k-mer の深さの見積り</param>
        /// <returns>組むなら真</returns>
        public static bool Is働く(Parameters p_引数, ulong p_深さ)
        {
            return p_深さ is > 0UL and < C_働く深さの上限
                && p_引数.A_k長 > C_段群[^1].A_k長
                && !p_引数.A_Isk長明示指定
                && !p_引数.A_Iskmerカットオフ明示指定
                && p_引数.A_変異の書き方 == 変異の書き方.通す
                && !p_引数.A_Isアンプリコン;
        }

        /// <summary>
        /// 小片を除いた索引に、ウイルスのゲノムでは説明できない数の k-mer が残っているか
        /// </summary>
        /// <param name="p_kmer数">残った k-mer の数</param>
        /// <returns>多すぎるなら真</returns>
        public static bool Is多すぎる(int p_kmer数)
        {
            return p_kmer数 > C_残るkmerの上限;
        }

        /// <summary>
        /// どこにも繋がらない短い小片の k-mer を、索引から除く
        /// </summary>
        /// <param name="p_索引">カットオフを掛けた索引 (小片の k-mer はここから消える)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>除いた小片の数</returns>
        public static int V_除く_小片(TrustedKmerIndex p_索引, int p_k長)
        {
            var l_小片群 = UnitigBuilder.Get_unitig群(p_索引).Where(x => x.Length < C_残す最短 && Is孤立(x)).ToList();
            foreach (var l_小片 in l_小片群)
            {
                TipClipper.V_除去_枝(p_索引, l_小片);
            }

            return l_小片群.Count;

            bool Is孤立(string p_配列)
            {
                var l_塩基列 = Util.V_変換_塩基列(p_配列);
                return p_索引.Get_入次数(l_塩基列.AsSpan(0, p_k長)) == 0 && p_索引.Get_出次数(l_塩基列.AsSpan(l_塩基列.Length - p_k長)) == 0;
            }
        }

        /// <summary>
        /// 組んだ unitig のうち、次の k に使うものを返す (環は、次の k の k-mer が継ぎ目も跨ぐように頭を後ろに足す)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">組んだ k 長</param>
        /// <param name="p_組み上げのk長">いちばん大きい k 長</param>
        /// <returns>使う配列群</returns>
        public static List<string> Get_使う配列群(IEnumerable<string> p_unitig群, int p_k長, int p_組み上げのk長)
        {
            return [.. p_unitig群.Where(static x => x.Length >= C_残す最短).Select(x => CircularGenomeResolver.Is環に閉じる(x, p_k長) ? x + x[(p_k長 - 1)..Math.Min(x.Length, p_組み上げのk長 - 1)] : x)];
        }

        /// <summary>
        /// 配列のうち、索引に k-mer がなく、その前か後ろが行き止まりになっている区間を返す
        /// </summary>
        /// <param name="p_配列群">前の段で組んだ配列群</param>
        /// <param name="p_索引">次の k で数え、カットオフを掛けた索引</param>
        /// <param name="p_k長">次の k 長</param>
        /// <returns>足りない k-mer だけを含む区間の配列群</returns>
        public static List<string> Get_足りない区間群(IEnumerable<string> p_配列群, TrustedKmerIndex p_索引, int p_k長)
        {
            List<string> l_結果 = [];
            foreach (var l_配列 in p_配列群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                var l_数 = l_塩基列.Length - p_k長 + 1;
                for (var l_始め = 0; l_始め < l_数; l_始め++)
                {
                    if (p_索引.Haskmer(l_塩基列.AsSpan(l_始め, p_k長)))
                    {
                        continue;
                    }

                    var l_終わり = l_始め + 1;
                    while (l_終わり < l_数 && !p_索引.Haskmer(l_塩基列.AsSpan(l_終わり, p_k長)))
                    {
                        l_終わり++;
                    }

                    var l_Is前が続く = l_始め > 0 && p_索引.Get_出次数(l_塩基列.AsSpan(l_始め - 1, p_k長)) > 0;
                    var l_Is後ろが続く = l_終わり < l_数 && p_索引.Get_入次数(l_塩基列.AsSpan(l_終わり, p_k長)) > 0;
                    var l_Is前がある = l_始め > 0;
                    var l_Is後ろがある = l_終わり < l_数;
                    if ((l_Is前がある && !l_Is前が続く) || (l_Is後ろがある && !l_Is後ろが続く) || (!l_Is前がある && !l_Is後ろがある))
                    {
                        l_結果.Add(l_配列[l_始め..(l_終わり + p_k長 - 1)]);
                    }

                    l_始め = l_終わり;
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 前の段で組んだ配列を、どの k-mer も決めた回数だけ数えられるように FASTQ へ書き出す
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_回数">配列ごとに書く回数</param>
        /// <param name="p_パス">書き出し先</param>
        public static void V_書き出し(IEnumerable<string> p_配列群, ulong p_回数, string p_パス)
        {
            using var l_書き込み = new FastqWriter(p_パス);
            var l_番号 = 0;
            foreach (var l_配列 in p_配列群)
            {
                var l_品質 = new string(C_品質の文字, l_配列.Length);
                for (var l_回 = 0UL; l_回 < p_回数; l_回++)
                {
                    l_書き込み.V_書き込み(FormattableString.Invariant($"@s{l_番号++}"), l_配列, l_品質);
                }
            }
        }

        #endregion
    }
}
