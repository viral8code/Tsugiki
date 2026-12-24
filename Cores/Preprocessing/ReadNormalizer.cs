using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.Preprocessing
{
    /// <summary>
    /// 深さが極端なリードを、リードごとの k-mer の深さに合わせて間引く
    /// </summary>
    /// <remarks>
    /// 全体を一律に間引くと、もとから浅い領域まで薄くなって切れる。
    /// そこで、リード (ペアなら 2 本合わせて) の k-mer の出現回数から、そのリードがいる場所の深さを見積もり、
    /// 目標の深さ / その深さ の確率で残す。
    /// 深さは、誤りで壊れた k-mer (出現回数が最大のおよそ 1 割に届かないもの) を除いた中央値にする。
    /// k がリード長に近いと、誤りが 1 つあるだけで k-mer の大半が壊れるので、ただの中央値では深さを低く見て、
    /// 誤りの多いリードほど残してしまう (その数は深さに比例して増える)。浅い領域のリードは全部残り、深い領域だけがおよそ目標の深さまで減る。
    /// 誤りの入った k-mer は深さに比例して数が増えるので、深さを揃えると誤りの k-mer は 1〜2 回に戻り、カットオフで切り分けられる。
    /// 残すかどうかはリードの通し番号から決めるので、同じ入力なら何度走らせても同じリードが残る。
    /// </remarks>
    internal static class ReadNormalizer
    {
        #region 定数

        /// <summary>
        /// 推定した深さが目標のこの倍以上のときだけ間引く
        /// </summary>
        public const ulong C_間引きを始める倍率 = 2UL;

        /// <summary>
        /// 一度にまとめて判定するリード (ペア) の数
        /// </summary>
        private const int C_まとめる数 = 8_192;

        /// <summary>
        /// 最大の出現回数に対してこの割合 (%) に届かない k-mer は、誤りで壊れたとみなして深さの見積りから除く
        /// </summary>
        public const ulong C_確かなkmerの割合 = 10UL;

        /// <summary>
        /// 深さの見積りで、誤りの裾と本物の山の間の谷とみなすのに要る、谷の先の山の延べ数の倍率
        /// </summary>
        public const double C_谷と山の比 = 2D;

        /// <summary>
        /// 深さの見積りで、谷から上だけの中央値を使うのに要る、谷から上の延べ数の割合
        /// </summary>
        public const double C_谷より上の割合の下限 = 0.1D;

        /// <summary>
        /// 深さを見積もるときに引く k-mer の間隔 (隣り合う k-mer はほとんど同じ回数なので、間を空けて引いても見積りは変わらない)
        /// </summary>
        public const int C_引くkmerの間隔 = 4;

        /// <summary>
        /// リードの端に続く浅い k-mer の並びを本物の浅い段とみるのに要る、並びの出現回数の中央値の下限
        /// </summary>
        public const ulong C_浅い段の下限 = 3UL;

        /// <summary>
        /// 浅い並びを本物の浅い段とみるのに要る、並びの出現回数の中央値の、リードの中の最大に対する比 (1 / この値)。
        /// 極端に深いデータでは、キメラや非特異的な増幅でできた配列も何度も読まれる
        /// </summary>
        public const ulong C_浅い段の比の逆数 = 1_000UL;

        /// <summary>
        /// 1 塩基だけ違う k-mer が、この倍以上多く出ていれば、その k-mer は読み誤りとみる
        /// </summary>
        public const ulong C_読み誤りとみる倍率 = 10UL;

        /// <summary>
        /// 浅い並びが読み誤りかを見る k-mer の数 (並びを等分した所から取る)
        /// </summary>
        private const int C_誤りを見るkmerの数 = 3;

        /// <summary>
        /// 残すかどうかを決める乱数の種
        /// </summary>
        private const ulong C_種 = 0x9E3779B97F4A7C15UL;

        /// <summary>
        /// 2^-53 (64 ビットの値を [0, 1) の小数に直す)
        /// </summary>
        private const double C_2の負53乗 = 1D / (1UL << 53);

        /// <summary>
        /// 間引いたリードのファイル名の書式 ({0}: ライブラリ番号、{1}: 1 か 2)
        /// </summary>
        private const string C_ファイル名の書式 = "lib{0}_{1}.fastq";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 出現回数ヒストグラムから、k-mer の深さを見積もる (延べ数で重みを付けた中央値、1 回しか出ない k-mer は除く)
        /// </summary>
        /// <param name="p_ヒストグラム">出現回数ごとの k-mer 種類数</param>
        /// <returns>見積もった深さ、数える k-mer がなければ 0</returns>
        /// <remarks>
        /// 山の位置を探す方法は走査の上限 (1 万回) を超える深さで使えなくなるので、上限のない見積もりを使う。
        /// 延べ数で重みを付けると、数の多い誤りの k-mer (出現回数は小さい) にほとんど引っ張られない。
        /// ただし誤りの延べ数が本物を上回るデータ (アダプターの読み抜けや逆転写の誤りが多い、数千倍の RNA ウイルス) では、
        /// 中央値が誤りの側に落ちて深さを桁違いに低く見て、間引かれずに組めなくなる (インフルエンザ PR8 の ERR2096902 で 6 倍と見た)。
        /// そこで延べ数を出現回数の 2 の冪ごとの区間にまとめ、浅い側から減っていく誤りの裾が、ふたたび増えて本物の山になる谷を探す。
        /// 谷の先の山が谷の C_谷と山の比 倍以上あり、谷から上の延べ数が全体の C_谷より上の割合の下限 以上なら、谷から上だけの重み付き中央値も求め、大きいほうを見積りとする。
        /// </remarks>
        public static ulong Get_深さの見積り(IReadOnlyDictionary<ulong, long> p_ヒストグラム)
        {
            var l_対象 = p_ヒストグラム.Where(static x => x.Key >= 2UL && x.Value > 0L).OrderBy(static x => x.Key).ToList();
            var l_全体 = Get_重み付き中央値(l_対象);
            if (Get_谷の出現回数(l_対象) is not { } l_谷)
            {
                return l_全体;
            }

            var l_谷より上 = l_対象.Where(x => x.Key >= l_谷).ToList();
            var l_全体の延べ数 = l_対象.Sum(static x => (double)x.Key * x.Value);
            var l_谷より上の延べ数 = l_谷より上.Sum(static x => (double)x.Key * x.Value);
            return l_谷より上の延べ数 >= C_谷より上の割合の下限 * l_全体の延べ数 ? Math.Max(l_全体, Get_重み付き中央値(l_谷より上)) : l_全体;
        }

        /// <summary>
        /// 見積もった深さと目標から、間引くかどうかを決める
        /// </summary>
        /// <param name="p_深さの見積り">見積もった k-mer の深さ</param>
        /// <param name="p_目標の深さ">残す k-mer の深さ (0 なら間引かない)</param>
        /// <returns>間引くなら真</returns>
        public static bool Is間引く(ulong p_深さの見積り, ulong p_目標の深さ)
        {
            return p_目標の深さ > 0UL && p_深さの見積り >= p_目標の深さ * C_間引きを始める倍率;
        }

        /// <summary>
        /// リード (ペア) を残すかどうかを決める
        /// </summary>
        /// <param name="p_通し番号">入力全体でのリード (ペア) の通し番号</param>
        /// <param name="p_深さ">そのリードの k-mer の出現回数の中央値</param>
        /// <param name="p_目標の深さ">残す k-mer の深さ</param>
        /// <returns>残すなら真</returns>
        public static bool Is残す(ulong p_通し番号, ulong p_深さ, ulong p_目標の深さ)
        {
            return p_深さ <= p_目標の深さ || Get_一様乱数(p_通し番号) * p_深さ < p_目標の深さ;
        }

        /// <summary>
        /// リード (ペア) の k-mer の出現回数から、その場所の深さを見積もる (誤りで壊れた k-mer を除いた中央値、並びは書き換える)
        /// </summary>
        /// <param name="p_値群">リード (ペア) の k-mer の出現回数</param>
        /// <returns>見積もった深さ、確かな k-mer がなければ 0</returns>
        public static ulong Get_リードの深さ(List<ulong> p_値群)
        {
            if (p_値群.Count == 0)
            {
                return 0UL;
            }

            var l_下限 = Math.Max(1UL, p_値群.Max() * C_確かなkmerの割合 / 100UL);
            _ = p_値群.RemoveAll(x => x < l_下限);
            return Get_中央値(p_値群);
        }

        /// <summary>
        /// 深さの段差をまたぐリード (ペア) の深さを見積もる (並びは書き換える)
        /// </summary>
        /// <param name="p_値群">R1、R2 の順に並べた、引いた k-mer の出現回数</param>
        /// <param name="p_位置群">p_値群 と同じ順の、k-mer のリードの中での始まりの位置</param>
        /// <param name="p_R1の数">p_値群 のうち R1 の k-mer の数 (シングルエンドなら全部)</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_Is段差">浅い段を見て深さを下げたなら真</param>
        /// <param name="Is読み誤り">p_値群 の番号から、その k-mer が読み誤りかを返す関数 (なければ調べない)</param>
        /// <returns>見積もった深さ、確かな k-mer がなければ 0</returns>
        /// <remarks>
        /// タイル状のアンプリコンでは、隣のアンプリコンとの重なりの所だけが何十倍も深く、そこから始まるリードの残りが浅い。
        /// 最大の 1 割に届かない k-mer を誤りとして除くと浅い側がまるごと消え、重なりの深さで間引かれて浅いアンプリコンが組めなくなる。
        /// 読み誤り 1 つが壊す k-mer は始まりの位置で k 個までなので、リードの端から始まりの位置で k 以上続く浅い並びは、
        /// 誤りではなく浅い段とみて、その中央値 (C_浅い段の下限 以上で、最大の C_浅い段の比の逆数 分の 1 以上のとき) と確かな k-mer の中央値の小さいほうを深さにする。
        /// リードの中ほどの浅い並びは 2k 以上の幅を求める (k 以内で固まった 2 つの違い (少数派の株) が壊す幅は 2k 未満)。
        /// 数千倍より深いデータでは、読み誤りの k-mer も何度も出るので、出現回数だけでは末尾に誤りの続くリードと見分けられない。
        /// 並びの中の k-mer を C_誤りを見るkmerの数 個だけ調べ、過半数が読み誤りなら浅い段とみない。
        /// アンプリコンを丸ごと 1 本に繋いだリードでは、両端が隣との深い重なりで、浅い所は中ほどにある。
        /// タイル状のアンプリコンのデータでだけ使う (株の混ざったショットガンでは、少数株のリードの残り方が変わり、切る書き方で配列が細かく切れた)。
        /// </remarks>
        public static ulong Get_段差を見たリードの深さ(List<ulong> p_値群, List<int> p_位置群, int p_R1の数, int p_k長, out bool p_Is段差, Func<int, bool>? Is読み誤り = null)
        {
            p_Is段差 = false;
            if (p_値群.Count == 0)
            {
                return 0UL;
            }

            var l_最大 = p_値群.Max();
            var l_下限 = Math.Max(1UL, l_最大 * C_確かなkmerの割合 / 100UL);
            var l_段の下限 = Math.Max(C_浅い段の下限, l_最大 / C_浅い段の比の逆数);
            var l_浅い段 = ulong.MaxValue;
            foreach (var (l_始め, l_終わり) in new[] { (0, p_R1の数), (p_R1の数, p_値群.Count) })
            {
                if (l_終わり - l_始め <= 0)
                {
                    continue;
                }

                // 浅い k-mer の連なりごとに、端に続くものは k 以上、中ほどのものは 2k 以上の幅があれば浅い段とみる
                var l_位置 = l_始め;
                while (l_位置 < l_終わり)
                {
                    if (p_値群[l_位置] >= l_下限)
                    {
                        l_位置++;
                        continue;
                    }

                    var l_から = l_位置;
                    while (l_位置 < l_終わり && p_値群[l_位置] < l_下限)
                    {
                        l_位置++;
                    }

                    var l_Is端 = l_から == l_始め || l_位置 == l_終わり;
                    if (p_位置群[l_位置 - 1] - p_位置群[l_から] < (l_Is端 ? p_k長 : 2 * p_k長))
                    {
                        continue;
                    }

                    var l_中央値 = Get_中央値(p_値群.GetRange(l_から, l_位置 - l_から));
                    var l_幅 = l_位置 - l_から;
                    if (l_中央値 >= l_段の下限
                        && l_中央値 < l_浅い段
                        && (Is読み誤り is null || 2 * Enumerable.Range(1, C_誤りを見るkmerの数).Count(x => Is読み誤り(l_から + (l_幅 * x / (C_誤りを見るkmerの数 + 1)))) <= C_誤りを見るkmerの数))
                    {
                        l_浅い段 = l_中央値;
                    }
                }
            }

            var l_確か = Get_リードの深さ(p_値群);
            p_Is段差 = l_浅い段 < l_確か;
            return Math.Min(l_確か, l_浅い段);
        }

        /// <summary>
        /// 値の中央値を返す (並びは書き換える)、空なら 0
        /// </summary>
        /// <param name="p_値群">出現回数の並び</param>
        /// <returns>中央値 (偶数個なら下側)</returns>
        public static ulong Get_中央値(List<ulong> p_値群)
        {
            if (p_値群.Count == 0)
            {
                return 0UL;
            }

            p_値群.Sort();
            return p_値群[(p_値群.Count - 1) / 2];
        }

        /// <summary>
        /// k-mer が読み誤りか (1 塩基だけ違う k-mer に、C_読み誤りとみる倍率 以上多く出るものがある)
        /// </summary>
        /// <param name="p_塩基列">k-mer (塩基 ID の列)</param>
        /// <param name="p_kmerインデックス">出現回数を引ける索引</param>
        /// <returns>読み誤りとみれば真</returns>
        public static bool Is読み誤りのkmer(byte[] p_塩基列, TrustedKmerIndex p_kmerインデックス)
        {
            var l_下限 = C_読み誤りとみる倍率 * Math.Max(1UL, p_kmerインデックス.Get_カバレッジ(p_塩基列));
            var l_違う = (byte[])p_塩基列.Clone();
            for (var l_位置 = 0; l_位置 < l_違う.Length; l_位置++)
            {
                for (var l_塩基 = (byte)Consts.塩基ID.A; l_塩基 <= (byte)Consts.塩基ID.T; l_塩基++)
                {
                    if (l_塩基 == p_塩基列[l_位置])
                    {
                        continue;
                    }

                    l_違う[l_位置] = l_塩基;
                    if (p_kmerインデックス.Get_カバレッジ(l_違う) >= l_下限)
                    {
                        return true;
                    }
                }

                l_違う[l_位置] = p_塩基列[l_位置];
            }

            return false;
        }

        /// <summary>
        /// 1 本のリードの k-mer の出現回数を、間隔を空けて並びに足す (品質が下限未満の塩基は N とみなす、数えるときと同じ扱い)
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <param name="p_クオリティ">クオリティ</param>
        /// <param name="p_品質下限">これ未満の文字の塩基を N とみなす</param>
        /// <param name="p_kmerインデックス">カットオフを掛けた (出現回数を引ける) 索引</param>
        /// <param name="p_値群">足す先</param>
        /// <param name="p_位置群">引いた k-mer のリードの中での始まりの位置を足す先 (要らなければ null)</param>
        public static void V_追加_出現回数(string p_配列, string p_クオリティ, int p_品質下限, TrustedKmerIndex p_kmerインデックス, List<ulong> p_値群, List<int>? p_位置群 = null)
        {
            var l_k長 = p_kmerインデックス.A_k長;
            if (p_配列.Length < l_k長)
            {
                return;
            }

            if (l_k長 <= TrustedKmerIndex.C_パック値のk上限)
            {
                var l_窓 = new RollingKmer(l_k長);
                for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
                {
                    if (l_窓.Is成功_追加(p_クオリティ[l_位置] < p_品質下限 ? 'N' : p_配列[l_位置], out var l_キー) && (l_位置 - l_k長 + 1) % C_引くkmerの間隔 == 0)
                    {
                        p_値群.Add(p_kmerインデックス.Get_カバレッジ_正規形(l_キー.A_上位, l_キー.A_下位));
                        p_位置群?.Add(l_位置 - l_k長 + 1);
                    }
                }

                return;
            }

            var l_長い窓 = new WideRollingKmer(l_k長);
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                if (l_長い窓.Is成功_追加(p_クオリティ[l_位置] < p_品質下限 ? 'N' : p_配列[l_位置], out var l_キー) && (l_位置 - l_k長 + 1) % C_引くkmerの間隔 == 0)
                {
                    p_値群.Add(p_kmerインデックス.Get_カバレッジ_正規形(l_キー));
                    p_位置群?.Add(l_位置 - l_k長 + 1);
                }
            }
        }

        /// <summary>
        /// 全ライブラリのリードを間引いて書き出す
        /// </summary>
        /// <param name="p_引数">ライブラリと Phred オフセットを持つ設定</param>
        /// <param name="p_kmerインデックス">全リードで数え、カットオフを掛けた (出現回数を引ける) 索引</param>
        /// <param name="p_書き出し先">間引いたリードを置くディレクトリ</param>
        /// <param name="p_目標の深さ">残す k-mer の深さ</param>
        /// <param name="p_残した数">残したリード (ペア) の数</param>
        /// <param name="p_総数">読んだリード (ペア) の数</param>
        /// <param name="p_段差の数">深さの段差をまたぐとみて、浅い段の深さで残すかを決めたリード (ペア) の数</param>
        /// <returns>間引いたリードのファイルと Phred オフセット (R1・R2 をライブラリの順に)</returns>
        public static List<(string A_パス, int A_Phredオフセット)> Get_間引いたファイル群(Parameters p_引数, TrustedKmerIndex p_kmerインデックス, string p_書き出し先, ulong p_目標の深さ, out long p_残した数, out long p_総数, out long p_段差の数)
        {
            _ = Directory.CreateDirectory(p_書き出し先);
            List<(string A_パス, int A_Phredオフセット)> l_ファイル群 = [];
            var l_通し番号 = 0UL;
            p_残した数 = 0L;
            p_総数 = 0L;
            p_段差の数 = 0L;
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                var l_Phred = p_引数.Get_Phredオフセット(l_引);
                var l_Isペアエンド = !string.IsNullOrWhiteSpace(l_逆リード);
                var l_出力1 = Path.Combine(p_書き出し先, string.Format(System.Globalization.CultureInfo.InvariantCulture, C_ファイル名の書式, l_引 + 1, 1));
                var l_出力2 = l_Isペアエンド ? Path.Combine(p_書き出し先, string.Format(System.Globalization.CultureInfo.InvariantCulture, C_ファイル名の書式, l_引 + 1, 2)) : null;
                var (l_残した数, l_総数, l_段差の数) = V_間引き_ライブラリ(l_順リード, l_Isペアエンド ? l_逆リード : null, l_出力1, l_出力2, l_Phred + p_引数.A_クオリティカットオフ, p_kmerインデックス, p_目標の深さ, p_引数.A_Isアンプリコン, ref l_通し番号);
                p_残した数 += l_残した数;
                p_総数 += l_総数;
                p_段差の数 += l_段差の数;
                l_ファイル群.Add((l_出力1, l_Phred));
                if (l_出力2 is not null)
                {
                    l_ファイル群.Add((l_出力2, l_Phred));
                }
            }

            return l_ファイル群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 延べ数で重みを付けた出現回数の中央値
        /// </summary>
        /// <param name="p_対象">出現回数の小さい順に並べた (出現回数, 種類数)</param>
        /// <returns>中央値、なければ 0</returns>
        private static ulong Get_重み付き中央値(IReadOnlyList<KeyValuePair<ulong, long>> p_対象)
        {
            var l_延べ数の総和 = p_対象.Sum(static x => (double)x.Key * x.Value);
            if (l_延べ数の総和 <= 0D)
            {
                return 0UL;
            }

            var l_累積 = 0D;
            foreach (var (l_出現回数, l_頻度) in p_対象)
            {
                l_累積 += (double)l_出現回数 * l_頻度;
                if (l_累積 * 2D >= l_延べ数の総和)
                {
                    return l_出現回数;
                }
            }

            return p_対象[^1].Key;
        }

        /// <summary>
        /// 延べ数を出現回数の 2 の冪ごとの区間にまとめ、誤りの裾と本物の山の間の谷を探す
        /// </summary>
        /// <param name="p_対象">出現回数の小さい順に並べた (出現回数, 種類数)</param>
        /// <returns>谷の区間の下端の出現回数、谷がなければ null</returns>
        private static ulong? Get_谷の出現回数(IReadOnlyList<KeyValuePair<ulong, long>> p_対象)
        {
            var l_区間 = new SortedDictionary<int, double>();
            foreach (var (l_出現回数, l_頻度) in p_対象)
            {
                var l_番号 = 63 - System.Numerics.BitOperations.LeadingZeroCount(l_出現回数);
                l_区間[l_番号] = l_区間.GetValueOrDefault(l_番号) + ((double)l_出現回数 * l_頻度);
            }

            var l_番号群 = l_区間.Keys.ToList();
            for (var l_位置 = 0; l_位置 + 1 < l_番号群.Count; l_位置++)
            {
                var l_ここ = l_区間[l_番号群[l_位置]];
                if (l_ここ >= l_区間[l_番号群[l_位置 + 1]])
                {
                    continue;
                }

                var l_山 = l_番号群.Skip(l_位置 + 1).Max(x => l_区間[x]);
                if (l_山 >= C_谷と山の比 * l_ここ)
                {
                    return 1UL << l_番号群[l_位置];
                }
            }

            return null;
        }

        /// <summary>
        /// 通し番号から [0, 1) の一様乱数を作る (splitmix64)
        /// </summary>
        /// <param name="p_通し番号">リード (ペア) の通し番号</param>
        /// <returns>[0, 1) の値</returns>
        private static double Get_一様乱数(ulong p_通し番号)
        {
            var l_値 = p_通し番号 + C_種;
            l_値 = (l_値 ^ (l_値 >> 30)) * 0xBF58476D1CE4E5B9UL;
            l_値 = (l_値 ^ (l_値 >> 27)) * 0x94D049BB133111EBUL;
            l_値 ^= l_値 >> 31;
            return (l_値 >> 11) * C_2の負53乗;
        }

        /// <summary>
        /// 1 ライブラリのリードを間引いて書き出す (まとめて読み、判定は並列、書き出しは読んだ順)
        /// </summary>
        /// <param name="p_順リード">R1 (シングルエンドならそのファイル)</param>
        /// <param name="p_逆リード">R2、シングルエンドなら null</param>
        /// <param name="p_出力1">R1 の書き出し先</param>
        /// <param name="p_出力2">R2 の書き出し先、シングルエンドなら null</param>
        /// <param name="p_品質下限">これ未満の文字の塩基を N とみなす</param>
        /// <param name="p_kmerインデックス">出現回数を引ける索引</param>
        /// <param name="p_目標の深さ">残す k-mer の深さ</param>
        /// <param name="p_Is段差を見る">真なら深さの段差を見てリードの深さを決める (タイル状のアンプリコンのとき)</param>
        /// <param name="p_通し番号">入力全体での通し番号 (読んだ分だけ進める)</param>
        /// <returns>残した数と読んだ数、浅い段を見て深さを下げた数</returns>
        private static (long A_残した数, long A_総数, long A_段差の数) V_間引き_ライブラリ(string p_順リード, string? p_逆リード, string p_出力1, string? p_出力2, int p_品質下限, TrustedKmerIndex p_kmerインデックス, ulong p_目標の深さ, bool p_Is段差を見る, ref ulong p_通し番号)
        {
            using var l_読み込み1 = new FastqReader(p_順リード);
            using var l_読み込み2 = p_逆リード is null ? null : new FastqReader(p_逆リード);
            using var l_書き込み1 = new FastqWriter(p_出力1);
            using var l_書き込み2 = p_出力2 is null ? null : new FastqWriter(p_出力2);
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) };
            var l_残した数 = 0L;
            var l_総数 = 0L;
            var l_段差の数 = 0L;
            var l_束1 = new List<(string A_ID, string A_配列, string A_クオリティ)>(C_まとめる数);
            var l_束2 = new List<(string A_ID, string A_配列, string A_クオリティ)>(C_まとめる数);
            var l_残す = new bool[C_まとめる数];
            while (l_読み込み1.Has続き() || (l_読み込み2?.Has続き() ?? false))
            {
                if (l_読み込み2 is null)
                {
                    V_読み込み_束(l_読み込み1, l_束1);
                }
                else
                {
                    Parallel.Invoke(() => V_読み込み_束(l_読み込み1, l_束1), () => V_読み込み_束(l_読み込み2, l_束2));
                    while (l_束1.Count < l_束2.Count)
                    {
                        l_束1.Add((string.Empty, string.Empty, string.Empty));
                    }

                    while (l_束2.Count < l_束1.Count)
                    {
                        l_束2.Add((string.Empty, string.Empty, string.Empty));
                    }
                }

                var l_開始番号 = p_通し番号;
                _ = Parallel.For(0, l_束1.Count, l_並列, () => (new List<ulong>(), new List<int>()), (i, _, l_作業) =>
                {
                    var (l_値群, l_位置群) = l_作業;
                    l_値群.Clear();
                    l_位置群.Clear();
                    V_追加_出現回数(l_束1[i].A_配列, l_束1[i].A_クオリティ, p_品質下限, p_kmerインデックス, l_値群, l_位置群);
                    var l_R1の数 = l_値群.Count;
                    if (l_読み込み2 is not null)
                    {
                        V_追加_出現回数(l_束2[i].A_配列, l_束2[i].A_クオリティ, p_品質下限, p_kmerインデックス, l_値群, l_位置群);
                    }

                    var l_Is段差 = false;
                    var l_深さ = p_Is段差を見る ? Get_段差を見たリードの深さ(l_値群, l_位置群, l_R1の数, p_kmerインデックス.A_k長, out l_Is段差, x => Is読み誤りのkmer(Util.V_変換_塩基列((x < l_R1の数 ? l_束1[i] : l_束2[i]).A_配列.Substring(l_位置群[x], p_kmerインデックス.A_k長)), p_kmerインデックス)) : Get_リードの深さ(l_値群);
                    l_残す[i] = Is残す(l_開始番号 + (ulong)i, l_深さ, p_目標の深さ);
                    if (l_Is段差)
                    {
                        Interlocked.Increment(ref l_段差の数);
                    }

                    return l_作業;
                }, static _ => { });
                for (var l_番号 = 0; l_番号 < l_束1.Count; l_番号++)
                {
                    if (!l_残す[l_番号])
                    {
                        continue;
                    }

                    if (l_束1[l_番号].A_ID.Length > 0)
                    {
                        l_書き込み1.V_書き込み(l_束1[l_番号].A_ID, l_束1[l_番号].A_配列, l_束1[l_番号].A_クオリティ);
                    }

                    if (l_書き込み2 is not null && l_束2[l_番号].A_ID.Length > 0)
                    {
                        l_書き込み2.V_書き込み(l_束2[l_番号].A_ID, l_束2[l_番号].A_配列, l_束2[l_番号].A_クオリティ);
                    }

                    l_残した数++;
                }

                l_総数 += l_束1.Count;
                p_通し番号 += (ulong)l_束1.Count;
            }

            return (l_残した数, l_総数, l_段差の数);
        }

        /// <summary>
        /// 束が埋まるかファイルが尽きるまでレコードを読む (束は空にしてから詰める)
        /// </summary>
        /// <param name="p_読み込み">FASTQ の読み手</param>
        /// <param name="p_束">詰める先</param>
        private static void V_読み込み_束(FastqReader p_読み込み, List<(string A_ID, string A_配列, string A_クオリティ)> p_束)
        {
            p_束.Clear();
            while (p_束.Count < C_まとめる数 && p_読み込み.Has続き())
            {
                p_束.Add(p_読み込み.Get_次のレコード());
            }
        }

        #endregion
    }
}
