using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 繋いだ所をまたぐリード対の数と距離が、周りから見込まれるものと合うかを点検する (配列は変えない)
    /// </summary>
    /// <remarks>
    /// リードの多数決との比べでは、縦の繰り返しの回数の誤りも、反復の別の写しへ繋いだ誤りも見えない。
    /// 長い断片ほど繋いだ所をまたぎやすく、反復の中のリードは置けないので、距離の中央値をそのまま全体の挿入長と比べると、正しい所でもずれる。
    /// そこで、所ごとに、周りのリードの頭の数と断片長の分布から、置ける位置だけを数えて見込みを作る。
    /// 断片長が広く散るライブラリでは、塩基を落としても中央値は動かず、またぐ対の数だけが減る。長さのずれは、数と距離の分布の両方を最もよく説明する値として見積もる。
    /// 数は深さの偏りでも動くので、数の揺れの大きさを繋いでいない所で測り、揺れの大きい試料では距離の分布のほうを重くみる。
    /// それでも残るずれと揺れは試料ごとに違うので、繋いでいない所で同じ値を測り、その中央値を 0 とみて、揺れを超えたものだけを疑う (REAPR がしきい値を試料から決めるのに倣った)。
    /// 繋いだ所はもともとリードの浅い谷に多く、谷でもまたぐ対は減る。塩基が落ちていれば、落ちた所に乗る相方がどこにも置けなくなるので、欠けを疑うのは、置けない相方も増えているときだけにする。
    /// 数と距離は別々に判定する (1 つの値にまとめると、片方だけに出る誤りが埋もれる)。
    /// </remarks>
    internal static class PairDistanceChecker
    {
        #region 定数

        /// <summary>
        /// 繋いだ所の前後に見る塩基数。対の距離の上限でもある
        /// </summary>
        public const int C_窓の片側 = 1_500;

        /// <summary>
        /// 比べるために見る、繋いでいない所の塩基数の上限
        /// </summary>
        public const int C_比べる塩基数の上限 = 200_000;

        /// <summary>
        /// 比べる所の間隔の下限 (塩基)
        /// </summary>
        public const int C_比べる所の間隔 = 50;

        /// <summary>
        /// 比べる所の数の目安 (超えるなら間隔を広げる)
        /// </summary>
        public const int C_比べる所の上限 = 1_000;

        /// <summary>
        /// しきい値を決めるのに要る、比べる所の数の下限
        /// </summary>
        public const int C_比べる所の下限 = 50;

        /// <summary>
        /// 断片長の分布を作るのに要る組の数の下限
        /// </summary>
        public const int C_分布を見る組の下限 = 500;

        /// <summary>
        /// 断片長の上限にする分位
        /// </summary>
        public const double C_断片長の上限の分位 = 0.99D;

        /// <summary>
        /// 判定するのに要る、またぐ対の見込みの下限 (余分に書いた所では見込みが小さく出るので、実際の対が足りれば距離だけは判定する)
        /// </summary>
        public const double C_見込みの下限 = 10D;

        /// <summary>
        /// 見込みに対する実際の割合がこれ以下なら、またぐ対がないとみる
        /// </summary>
        public const double C_対がないとみる割合 = 0.1D;

        /// <summary>
        /// 距離を判定するのに要る、またぐ対の位置の種類か、その見込みの下限 (同じ断片の写しだけで決めない)
        /// </summary>
        public const int C_位置の種類の下限 = 20;

        /// <summary>
        /// 疑うずれの下限 (塩基)
        /// </summary>
        public const int C_ずれの下限 = 10;

        /// <summary>
        /// ずれを入れたときの対数尤度が、ずれのないときをどれだけ上回れば疑うか (標準誤差の 3 倍に当たる)
        /// </summary>
        public const double C_対数尤度の差の下限 = 4.5D;

        /// <summary>
        /// 見積もるずれの上限 (塩基。欠けも余分も)
        /// </summary>
        public const int C_ずれの上限 = 300;

        /// <summary>
        /// 見積もるずれの刻み (塩基)
        /// </summary>
        public const int C_ずれの刻み = 5;

        /// <summary>
        /// 比べる所の揺れのうち、外れとして残す割合
        /// </summary>
        public const double C_外れの割合 = 0.01D;

        /// <summary>
        /// 断片長の分布をならす幅 (前後の塩基数)
        /// </summary>
        private const int C_ならす幅 = 5;

        /// <summary>
        /// 分布にない断片長にも残す割合 (外れた対 1 組だけで尤度が 0 にならないようにする)
        /// </summary>
        private const double C_外れた対の割合 = 0.001D;

        /// <summary>
        /// 中央値からの偏差の中央値を、正規分布の標準偏差に直す係数
        /// </summary>
        private const double C_中央値の偏差から標準偏差へ = 1.4826D;

        /// <summary>
        /// 目印の長さ
        /// </summary>
        private const int C_目印の長さ = PairLinkJoiner.C_目印の長さ;

        #endregion

        #region 型

        /// <summary>
        /// 繋いだ所
        /// </summary>
        /// <param name="A_配列番号">配列の番号</param>
        /// <param name="A_始まり">両側の配列を除いた間の始まり (環を回した後の位置)</param>
        /// <param name="A_終わり">間の終わり (含まない)</param>
        private readonly record struct 所(int A_配列番号, int A_始まり, int A_終わり);

        /// <summary>
        /// 目印の置き場所
        /// </summary>
        /// <param name="A_窓">窓の番号</param>
        /// <param name="A_位置">窓の中での始まり (順向き)</param>
        /// <param name="A_Is逆">逆相補の向きか</param>
        private readonly record struct 置き場所(int A_窓, int A_位置, bool A_Is逆);

        /// <summary>
        /// 1 か所で数えた、見込みと実際
        /// </summary>
        /// <param name="A_見込み">またぐ対の数の見込み</param>
        /// <param name="A_実際">またぐ対の数</param>
        /// <param name="A_種類">またぐ対の位置の種類</param>
        /// <param name="A_頭">距離ごとの、その距離に相手を置けるリードの頭の数 (両側の平均に、相方も置ける割合を掛けた値)</param>
        /// <param name="A_数">距離ごとの、またぐ対の数</param>
        private readonly record struct 数え(double A_見込み, int A_実際, int A_種類, double[] A_頭, int[] A_数)
        {
            /// <summary>
            /// 長さのずれを見積もれるだけの対があるか
            /// </summary>
            /// <remarks>
            /// 塩基を落とした所では、またぐ対そのものが減る。見込みが足りていれば、少ないことも証拠になる
            /// </remarks>
            public bool A_Is測れる => this.A_実際 > 0 && Math.Max(this.A_種類, this.A_見込み) >= C_位置の種類の下限;
        }

        /// <summary>
        /// 1 か所で見積もった長さのずれ (組んだ長さから本当の長さを引いた値)
        /// </summary>
        /// <param name="A_ずれ">対数尤度が最も高いずれ</param>
        /// <param name="A_幅">対数尤度が最大から 0.5 下がるまでの幅の半分 (標準誤差に当たる)</param>
        /// <param name="A_対数尤度群">ずれの候補ごとの対数尤度</param>
        private readonly record struct 見積もり(int A_ずれ, double A_幅, double[] A_対数尤度群);

        /// <summary>
        /// 対を置く範囲
        /// </summary>
        private sealed class 窓
        {
            /// <summary>
            /// 範囲を決めて作る
            /// </summary>
            /// <param name="p_配列番号">配列の番号</param>
            /// <param name="p_始まり">配列の中での始まり</param>
            /// <param name="p_長さ">長さ</param>
            public 窓(int p_配列番号, int p_始まり, int p_長さ)
            {
                this.A_配列番号 = p_配列番号;
                this.A_始まり = p_始まり;
                this.A_Is置ける = new bool[p_長さ];
                this.A_順の頭 = new int[p_長さ];
                this.A_逆の頭 = new int[p_長さ + 1];
                this.A_順の片割れ = new int[p_長さ];
                this.A_逆の片割れ = new int[p_長さ + 1];
            }

            /// <summary>
            /// 配列の番号
            /// </summary>
            public int A_配列番号 { get; }

            /// <summary>
            /// 配列の中での始まり
            /// </summary>
            public int A_始まり { get; }

            /// <summary>
            /// 長さ
            /// </summary>
            public int A_長さ => this.A_Is置ける.Length;

            /// <summary>
            /// 位置ごとの、そこから始まる目印が全体で 1 回だけ出るか
            /// </summary>
            public bool[] A_Is置ける { get; }

            /// <summary>
            /// 位置ごとの、そこから右へ読むリードの数
            /// </summary>
            public int[] A_順の頭 { get; }

            /// <summary>
            /// 位置ごとの、その手前から左へ読むリードの数
            /// </summary>
            public int[] A_逆の頭 { get; }

            /// <summary>
            /// <see cref="A_順の頭"/> のうち、相方がどこにも置けないリードの数
            /// </summary>
            public int[] A_順の片割れ { get; }

            /// <summary>
            /// <see cref="A_逆の頭"/> のうち、相方がどこにも置けないリードの数
            /// </summary>
            public int[] A_逆の片割れ { get; }

            /// <summary>
            /// 向かい合う対の (始まり, 終わり) と数。数え終えたら始まりの順に並べる
            /// </summary>
            public List<(int A_始め, int A_終わり, int A_数)> A_対群 { get; } = [];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 繋いだ所を 1 か所ずつ点検する
        /// </summary>
        /// <param name="p_配列群">配列 (環なら 1 周ぶん、重なりなし)</param>
        /// <param name="p_Is環">配列ごとの、環か</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (両側の k 塩基ずつを含む。向きは問わない)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_頭の対群">リード対の、それぞれの頭の目印を詰めた値</param>
        /// <returns>配列の中に見つかった所ごとの結果 (配列の番号、位置の順)</returns>
        public static List<繋ぎの点検> Get_点検の結果群(IReadOnlyList<string> p_配列群, IReadOnlyList<bool> p_Is環, IReadOnlyCollection<string> p_繋いだ所, int p_k長, IReadOnlyList<(ulong A_順, ulong A_逆)> p_頭の対群)
        {
            var (l_回した配列群, l_回した量, l_所群) = Get_所群(p_配列群, p_Is環, p_繋いだ所, p_k長);
            if (l_所群.Count == 0)
            {
                return [];
            }

            var l_窓群 = Get_窓群(l_回した配列群, l_所群);
            V_数える_対(l_窓群, Get_目印(l_窓群, l_回した配列群, p_Is環), p_頭の対群);
            if (Get_断片長の分布(l_窓群) is not { } l_分布)
            {
                return [.. l_所群.Select(x => Get_結果(x, default, 点検の判定.見えない, 0)).OrderBy(static x => x.A_配列番号).ThenBy(static x => x.A_位置)];
            }

            var l_相方の割合 = Get_相方の置ける割合(l_窓群, l_分布);
            var l_ならした分布 = Get_ならした分布(l_分布);
            var l_所の窓 = l_所群.Select(x => l_窓群.FindIndex(y => y.A_配列番号 == x.A_配列番号 && y.A_始まり <= x.A_始まり && x.A_終わり <= y.A_始まり + y.A_長さ)).ToList();
            var l_比べる所 = Get_比べる所(l_窓群, l_所群, l_所の窓, l_分布.Length - 1);
            var l_比べた数え = Get_数え群(l_比べる所);
            var l_所の数え = Get_数え群([.. l_所群.Zip(l_所の窓, (x, y) => (y, x.A_始まり - l_窓群[y].A_始まり, x.A_終わり - l_窓群[y].A_始まり))]);

            // しきい値は、繋いでいない所の揺れから決める。比べる所が足りなければ、その判定はしない
            var l_割合群 = l_比べた数え.Where(static x => x.A_見込み >= C_見込みの下限).Select(static x => x.A_実際 / x.A_見込み).Order().ToList();
            double? l_割合の下 = l_割合群.Count >= C_比べる所の下限 ? l_割合群[(int)(C_外れの割合 * l_割合群.Count)] : null;
            var l_測れる所 = l_比べた数え.Where(static x => x.A_Is測れる).ToArray();
            if (l_測れる所.Length < C_比べる所の下限)
            {
                return [.. l_所群.Zip(l_所の数え, (x, y) => Get_結果(x, y, Is対がない(y) ? 点検の判定.対がない : 点検の判定.見えない, 0)).OrderBy(static x => x.A_配列番号).ThenBy(static x => x.A_位置)];
            }

            var l_数の揺れ = Get_数の揺れ(l_測れる所, l_ならした分布);
            var l_比べた見積もり = Get_見積もり群(l_測れる所);
            var l_真ん中のずれ = (int)Math.Round(Get_中央値(l_比べた見積もり.Select(static x => (double)x.A_ずれ)) / C_ずれの刻み) * C_ずれの刻み;
            var l_残る揺れ = Get_残る揺れ(l_比べた見積もり, l_真ん中のずれ);
            var l_外れ具合の上 = l_比べた見積もり.Select(Get_外れ具合).Order().ElementAt((int)Math.Ceiling((1D - C_外れの割合) * l_比べた見積もり.Length) - 1);
            return [.. l_所群.Zip(l_所の窓).Zip(l_所の数え, (x, y) =>
            {
                var l_見積もり = y.A_Is測れる ? Get_見積もり(y, l_ならした分布, l_数の揺れ) : new 見積もり(l_真ん中のずれ, 0D, []);
                return Get_結果(x.First, y, Get_判定(x, y, l_見積もり), l_見積もり.A_ずれ - l_真ん中のずれ);
            }).OrderBy(static x => x.A_配列番号).ThenBy(static x => x.A_位置)];

            // 見積もりの幅と、試料に残る揺れの、何倍ずれているか
            double Get_外れ具合(見積もり p_見積もり)
            {
                return Math.Abs(p_見積もり.A_ずれ - l_真ん中のずれ) / Math.Sqrt((l_残る揺れ * l_残る揺れ) + (p_見積もり.A_幅 * p_見積もり.A_幅));
            }

            bool Is対がない(数え p_数え)
            {
                return p_数え.A_見込み >= C_見込みの下限 && l_割合の下 is { } l_下 && p_数え.A_実際 / p_数え.A_見込み is var l_割合 && l_割合 <= C_対がないとみる割合 && l_割合 < l_下;
            }

            点検の判定 Get_判定((所 A_所, int A_窓) p_所, 数え p_数え, 見積もり p_見積もり)
            {
                if (Is対がない(p_数え))
                {
                    return 点検の判定.対がない;
                }

                if (!p_数え.A_Is測れる)
                {
                    return p_数え.A_見込み < C_見込みの下限 || l_割合の下 is null ? 点検の判定.見えない : 点検の判定.合う;
                }

                var l_差 = p_見積もり.A_対数尤度群.Max() - p_見積もり.A_対数尤度群[(l_真ん中のずれ + C_ずれの上限) / C_ずれの刻み];
                var l_ずれ = p_見積もり.A_ずれ - l_真ん中のずれ;
                if (l_差 < C_対数尤度の差の下限 || Math.Abs(l_ずれ) <= C_ずれの下限 || Get_外れ具合(p_見積もり) <= l_外れ具合の上)
                {
                    return 点検の判定.合う;
                }

                var l_窓 = l_窓群[p_所.A_窓];
                return l_ずれ > 0 || Is相方が欠けた所に落ちる(l_窓, ((p_所.A_所.A_始まり + p_所.A_所.A_終わり) / 2) - l_窓.A_始まり, -l_ずれ, l_分布, l_相方の割合) ? 点検の判定.距離が合わない : 点検の判定.合う;
            }

            繋ぎの点検 Get_結果(所 p_所, 数え p_数え, 点検の判定 p_判定, int p_ずれ)
            {
                var l_真ん中 = (p_所.A_始まり + p_所.A_終わり) / 2;
                return new 繋ぎの点検(p_所.A_配列番号, ((l_真ん中 + l_回した量[p_所.A_配列番号]) % p_配列群[p_所.A_配列番号].Length) + 1, p_判定, p_数え.A_見込み, p_数え.A_実際, p_ずれ);
            }

            数え[] Get_数え群(IReadOnlyList<(int A_窓, int A_始まり, int A_終わり)> p_所群)
            {
                var l_数え群 = new 数え[p_所群.Count];
                _ = Parallel.For(0, p_所群.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_番 =>
                {
                    var (l_窓, l_始まり, l_終わり) = p_所群[l_番];
                    l_数え群[l_番] = Get_数え(l_窓群[l_窓], l_始まり, l_終わり, l_分布, l_相方の割合);
                });
                return l_数え群;
            }

            見積もり[] Get_見積もり群(数え[] p_数え群)
            {
                var l_見積もり群 = new 見積もり[p_数え群.Length];
                _ = Parallel.For(0, p_数え群.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, x => l_見積もり群[x] = Get_見積もり(p_数え群[x], l_ならした分布, l_数の揺れ));
                return l_見積もり群;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 繋いだ所を配列の中に探し、環は、所の間がいちばん空いた所で切った向きに回す
        /// </summary>
        /// <param name="p_配列群">配列</param>
        /// <param name="p_Is環">配列ごとの、環か</param>
        /// <param name="p_繋いだ所">繋いだ所の配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>回した配列、回した塩基数、所 (同じ配列の中では始まりの順)</returns>
        private static (List<string> A_配列群, List<int> A_回した量, List<所> A_所群) Get_所群(IReadOnlyList<string> p_配列群, IReadOnlyList<bool> p_Is環, IReadOnlyCollection<string> p_繋いだ所, int p_k長)
        {
            List<string> l_配列群 = [];
            List<int> l_回した量 = [];
            List<所> l_所群 = [];
            List<string> l_繋いだ所 = [.. p_繋いだ所];
            var l_索引 = new PathLocator(l_繋いだ所);
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                var l_配列 = p_配列群[l_番号];
                SortedSet<(int A_始まり, int A_長さ)> l_見つけた所 = [];
                // 環では、継ぎ目をまたぐ所も探す (1 周より長い所は見ない)
                var l_最長 = p_Is環[l_番号] ? l_繋いだ所.Select(static x => x.Length).Where(x => x <= l_配列.Length).DefaultIfEmpty(1).Max() : 1;
                foreach (var (l_所の番号, l_位置) in l_索引.Get_位置群(l_配列 + l_配列[..(l_最長 - 1)]))
                {
                    var l_所 = l_繋いだ所[l_所の番号];
                    if (l_所.Length <= l_配列.Length)
                    {
                        // 両側の k 塩基は元からの配列なので、間だけを見る
                        var l_余白 = Math.Min(p_k長, (l_所.Length - 1) / 2);
                        _ = l_見つけた所.Add(((l_位置 + l_余白) % l_配列.Length, l_所.Length - (2 * l_余白)));
                    }
                }

                var l_量 = 0;
                if (p_Is環[l_番号] && l_見つけた所.Count > 0)
                {
                    var l_並び = l_見つけた所.ToList();
                    var l_空き群 = l_並び.Select((x, y) => (A_終わり: x.A_始まり + x.A_長さ, A_空き: (y + 1 < l_並び.Count ? l_並び[y + 1].A_始まり : l_並び[0].A_始まり + l_配列.Length) - x.A_始まり - x.A_長さ));
                    var (l_終わり, l_空き) = l_空き群.MaxBy(static x => x.A_空き);
                    l_量 = (l_終わり + (Math.Max(0, l_空き) / 2)) % l_配列.Length;
                }

                l_配列群.Add(l_配列[l_量..] + l_配列[..l_量]);
                l_回した量.Add(l_量);
                // 所が配列の端をまたいだまま残る (1 周のほとんどが所の) ものは見ない
                l_所群.AddRange(l_見つけた所.Select(x => new 所(l_番号, (x.A_始まり - l_量 + l_配列.Length) % l_配列.Length, ((x.A_始まり - l_量 + l_配列.Length) % l_配列.Length) + x.A_長さ)).Where(x => x.A_終わり <= l_配列.Length).OrderBy(static x => x.A_始まり));
            }

            return (l_配列群, l_回した量, l_所群);
        }

        /// <summary>
        /// 繋いだ所の周りと、比べるための繋いでいない所を、重ならない窓にする
        /// </summary>
        /// <remarks>
        /// 窓の境をまたぐ対は数えられないので、窓と窓の間や配列の端までの余りが短ければ、窓に含める (短いゲノムでは全体が 1 つの窓になる)
        /// </remarks>
        /// <param name="p_配列群">配列</param>
        /// <param name="p_所群">繋いだ所 (配列の番号、始まりの順)</param>
        /// <returns>窓</returns>
        private static List<窓> Get_窓群(List<string> p_配列群, List<所> p_所群)
        {
            List<窓> l_窓群 = [];
            List<(int A_番号, int A_始まり, int A_長さ)> l_残り群 = [];
            var l_番号ごと = p_所群.ToLookup(static x => x.A_配列番号);
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                List<(int A_始まり, int A_終わり)> l_範囲群 = [];
                foreach (var l_所 in l_番号ごと[l_番号])
                {
                    var l_全長 = p_配列群[l_番号].Length;
                    var l_始まり = l_所.A_始まり < 2 * C_窓の片側 ? 0 : l_所.A_始まり - C_窓の片側;
                    var l_終わり = l_全長 - l_所.A_終わり < 2 * C_窓の片側 ? l_全長 : l_所.A_終わり + C_窓の片側;
                    if (l_範囲群.Count > 0 && l_始まり < l_範囲群[^1].A_終わり + C_窓の片側)
                    {
                        l_範囲群[^1] = (l_範囲群[^1].A_始まり, Math.Max(l_範囲群[^1].A_終わり, l_終わり));
                    }
                    else
                    {
                        l_範囲群.Add((l_始まり, l_終わり));
                    }
                }

                l_窓群.AddRange(l_範囲群.Select(x => new 窓(l_番号, x.A_始まり, x.A_終わり - x.A_始まり)));
                var l_前の終わり = 0;
                foreach (var (l_始まり, l_終わり) in l_範囲群.Append((p_配列群[l_番号].Length, 0)))
                {
                    l_残り群.Add((l_番号, l_前の終わり, l_始まり - l_前の終わり));
                    l_前の終わり = l_終わり;
                }
            }

            var l_残せる数 = C_比べる塩基数の上限;
            foreach (var (l_番号, l_始まり, l_長さ) in l_残り群.OrderByDescending(static x => x.A_長さ).ThenBy(static x => x.A_番号).ThenBy(static x => x.A_始まり))
            {
                var l_使う長さ = Math.Min(l_長さ, l_残せる数);
                if (l_使う長さ < C_窓の片側)
                {
                    break;
                }

                l_窓群.Add(new 窓(l_番号, l_始まり, l_使う長さ));
                l_残せる数 -= l_使う長さ;
            }

            return l_窓群;
        }

        /// <summary>
        /// 窓の中の、すべての配列の中で 1 回だけ出る目印を集め、窓に置ける位置を書き込む
        /// </summary>
        /// <param name="p_窓群">窓</param>
        /// <param name="p_配列群">すべての配列</param>
        /// <param name="p_Is環">配列ごとの、環か</param>
        /// <returns>詰めた値 (両方の向き) → 置き場所</returns>
        private static Dictionary<ulong, 置き場所> Get_目印(List<窓> p_窓群, List<string> p_配列群, IReadOnlyList<bool> p_Is環)
        {
            Dictionary<ulong, (置き場所 A_場所, int A_回数)> l_表 = new(KmerComparer.S_共通);
            for (var l_番号 = 0; l_番号 < p_窓群.Count; l_番号++)
            {
                var l_窓 = p_窓群[l_番号];
                var l_配列 = p_配列群[l_窓.A_配列番号].Substring(l_窓.A_始まり, l_窓.A_長さ);
                var l_逆 = Util.V_逆相補(l_配列);
                for (var l_位置 = 0; l_位置 + C_目印の長さ <= l_配列.Length; l_位置++)
                {
                    if (ReadStartCounter.Get_詰めた値(l_配列, l_位置, C_目印の長さ) is { } l_値 && ReadStartCounter.Get_詰めた値(l_逆, l_配列.Length - l_位置 - C_目印の長さ, C_目印の長さ) is { } l_逆の値)
                    {
                        l_表[l_値] = (new 置き場所(l_番号, l_位置, false), 0);
                        l_表[l_逆の値] = (new 置き場所(l_番号, l_位置, true), 0);
                    }
                }
            }

            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                var l_配列 = p_Is環[l_番号] ? p_配列群[l_番号] + p_配列群[l_番号][..Math.Min(p_配列群[l_番号].Length, C_目印の長さ - 1)] : p_配列群[l_番号];
                foreach (var l_向き in new[] { l_配列, Util.V_逆相補(l_配列), })
                {
                    for (var l_位置 = 0; l_位置 + C_目印の長さ <= l_向き.Length; l_位置++)
                    {
                        if (ReadStartCounter.Get_詰めた値(l_向き, l_位置, C_目印の長さ) is { } l_値)
                        {
                            ref var l_欄 = ref CollectionsMarshal.GetValueRefOrNullRef(l_表, l_値);
                            if (!Unsafe.IsNullRef(ref l_欄))
                            {
                                l_欄.A_回数++;
                            }
                        }
                    }
                }
            }

            Dictionary<ulong, 置き場所> l_目印 = new(KmerComparer.S_共通);
            foreach (var (l_値, (l_場所, l_回数)) in l_表)
            {
                if (l_回数 == 1)
                {
                    l_目印[l_値] = l_場所;
                    p_窓群[l_場所.A_窓].A_Is置ける[l_場所.A_位置] = true;
                }
            }

            return l_目印;
        }

        /// <summary>
        /// リードの頭と、向かい合う対を窓に数える
        /// </summary>
        /// <param name="p_窓群">窓 (ここに足す)</param>
        /// <param name="p_目印">目印の表</param>
        /// <param name="p_頭の対群">リード対の、頭の目印を詰めた値</param>
        private static void V_数える_対(List<窓> p_窓群, Dictionary<ulong, 置き場所> p_目印, IReadOnlyList<(ulong A_順, ulong A_逆)> p_頭の対群)
        {
            var l_対の数 = p_窓群.Select(static _ => new Dictionary<(int A_始め, int A_終わり), int>()).ToList();
            foreach (var (l_順の値, l_逆の値) in p_頭の対群)
            {
                var l_Is順 = p_目印.TryGetValue(l_順の値, out var l_場所1);
                var l_Is逆 = p_目印.TryGetValue(l_逆の値, out var l_場所2);
                if (l_Is順)
                {
                    V_数える_頭(l_場所1, l_Is逆);
                }

                if (l_Is逆)
                {
                    V_数える_頭(l_場所2, l_Is順);
                }

                if (!l_Is順 || !l_Is逆 || l_場所1.A_窓 != l_場所2.A_窓 || l_場所1.A_Is逆 == l_場所2.A_Is逆)
                {
                    continue;
                }

                var (l_始め, l_終わり) = l_場所1.A_Is逆 ? (l_場所2.A_位置, l_場所1.A_位置 + C_目印の長さ) : (l_場所1.A_位置, l_場所2.A_位置 + C_目印の長さ);
                if (l_終わり - l_始め is >= C_目印の長さ and <= C_窓の片側)
                {
                    var l_数 = l_対の数[l_場所1.A_窓];
                    l_数[(l_始め, l_終わり)] = l_数.GetValueOrDefault((l_始め, l_終わり)) + 1;
                }
            }

            for (var l_番号 = 0; l_番号 < p_窓群.Count; l_番号++)
            {
                p_窓群[l_番号].A_対群.AddRange(l_対の数[l_番号].Select(static x => (x.Key.A_始め, x.Key.A_終わり, x.Value)).Order());
            }

            void V_数える_頭(置き場所 p_場所, bool p_Is相方あり)
            {
                var l_窓 = p_窓群[p_場所.A_窓];
                if (p_場所.A_Is逆)
                {
                    l_窓.A_逆の頭[p_場所.A_位置 + C_目印の長さ]++;
                    l_窓.A_逆の片割れ[p_場所.A_位置 + C_目印の長さ] += p_Is相方あり ? 0 : 1;
                }
                else
                {
                    l_窓.A_順の頭[p_場所.A_位置]++;
                    l_窓.A_順の片割れ[p_場所.A_位置] += p_Is相方あり ? 0 : 1;
                }
            }
        }

        /// <summary>
        /// 向かい合う対の距離から、断片長の分布を作る
        /// </summary>
        /// <remarks>
        /// 長い断片ほど窓に収まる位置が少ないので、収まる位置の数で割る
        /// </remarks>
        /// <param name="p_窓群">対を数えた窓</param>
        /// <returns>断片長 → 割合 (合計 1。最後の添字が断片長の上限)。組が足りなければ null</returns>
        private static double[]? Get_断片長の分布(List<窓> p_窓群)
        {
            var l_数 = new double[C_窓の片側 + 1];
            foreach (var (l_始め, l_終わり, l_組数) in p_窓群.SelectMany(static x => x.A_対群))
            {
                l_数[l_終わり - l_始め] += l_組数;
            }

            if (l_数.Sum() < C_分布を見る組の下限)
            {
                return null;
            }

            for (var l_長さ = C_目印の長さ; l_長さ < l_数.Length; l_長さ++)
            {
                l_数[l_長さ] /= Math.Max(1L, p_窓群.Sum(x => Math.Max(0L, x.A_長さ - l_長さ + 1)));
            }

            var l_上限 = Get_分位(l_数, C_断片長の上限の分位);
            var l_合計 = l_数.Take(l_上限 + 1).Sum();
            return [.. l_数.Take(l_上限 + 1).Select(x => x / l_合計)];
        }

        /// <summary>
        /// 頭の置けたリードのうち、相方も見込みどおりに置ける割合 (読み誤りや、対の片方だけが短いものの分だけ 1 より小さい)
        /// </summary>
        /// <param name="p_窓群">対を数えた窓</param>
        /// <param name="p_分布">断片長の分布</param>
        /// <returns>割合</returns>
        private static double Get_相方の置ける割合(List<窓> p_窓群, double[] p_分布)
        {
            var l_見込み = p_窓群.AsParallel().Sum(x =>
            {
                var l_和 = 0D;
                for (var l_始め = 0; l_始め < x.A_長さ; l_始め++)
                {
                    if (x.A_順の頭[l_始め] == 0)
                    {
                        continue;
                    }

                    var l_確率 = 0D;
                    for (var l_長さ = C_目印の長さ; l_長さ < p_分布.Length && l_始め + l_長さ <= x.A_長さ; l_長さ++)
                    {
                        l_確率 += x.A_Is置ける[l_始め + l_長さ - C_目印の長さ] ? p_分布[l_長さ] : 0D;
                    }

                    l_和 += x.A_順の頭[l_始め] * l_確率;
                }

                return l_和;
            });
            var l_実際 = p_窓群.Sum(x => x.A_対群.Where(y => y.A_終わり - y.A_始め < p_分布.Length).Sum(static y => (long)y.A_数));
            return l_見込み > 0D ? l_実際 / l_見込み : 0D;
        }

        /// <summary>
        /// 繋いだ所からも窓の端からも、断片長の上限より離れた所を、同じ間隔で選ぶ
        /// </summary>
        /// <remarks>
        /// 窓の端の近くでは長い対が収まらず、見積もりが荒れる。それをしきい値に混ぜると、広く空いた所の誤りを見落とす。
        /// 短いゲノムで端から離れた所が足りないときは、端の近くも使う。
        /// </remarks>
        /// <param name="p_窓群">窓</param>
        /// <param name="p_所群">繋いだ所</param>
        /// <param name="p_所の窓">繋いだ所ごとの窓の番号</param>
        /// <param name="p_上限">断片長の上限</param>
        /// <returns>窓の番号と、窓の中での位置 (幅は 0)</returns>
        private static List<(int A_窓, int A_始まり, int A_終わり)> Get_比べる所(List<窓> p_窓群, List<所> p_所群, List<int> p_所の窓, int p_上限)
        {
            var l_避ける所 = p_所群.Zip(p_所の窓).ToLookup(static x => x.Second, x => (A_始まり: x.First.A_始まり - p_窓群[x.Second].A_始まり, A_終わり: x.First.A_終わり - p_窓群[x.Second].A_始まり));
            var l_間隔 = Math.Max(C_比べる所の間隔, p_窓群.Sum(static x => x.A_長さ) / C_比べる所の上限);
            var l_候補 = Enumerable.Range(0, p_窓群.Count).SelectMany(x => Enumerable.Range(1, p_窓群[x].A_長さ / l_間隔).Select(y => y * l_間隔).Where(y => l_避ける所[x].All(z => y < z.A_始まり - p_上限 || y > z.A_終わり + p_上限)).Select(y => (x, y, y))).ToList();
            var l_端から離れた所 = l_候補.Where(x => x.Item2 >= p_上限 && x.Item2 <= p_窓群[x.Item1].A_長さ - p_上限).ToList();
            return l_端から離れた所.Count >= C_比べる所の下限 ? l_端から離れた所 : l_候補;
        }

        /// <summary>
        /// ずれの見積もりに使う、ならした断片長の分布
        /// </summary>
        /// <param name="p_分布">断片長の分布</param>
        /// <returns>前後の長さで平均し、どの長さにもわずかな割合を残した分布 (ずれの上限の 2 倍まで後ろを延ばす)</returns>
        private static double[] Get_ならした分布(double[] p_分布)
        {
            var l_結果 = new double[p_分布.Length + (2 * C_ずれの上限)];
            for (var l_長さ = 0; l_長さ < l_結果.Length; l_長さ++)
            {
                var l_和 = 0D;
                for (var l_隣 = Math.Max(0, l_長さ - C_ならす幅); l_隣 <= Math.Min(p_分布.Length - 1, l_長さ + C_ならす幅); l_隣++)
                {
                    l_和 += p_分布[l_隣];
                }

                l_結果[l_長さ] = ((1D - C_外れた対の割合) * l_和 / ((2 * C_ならす幅) + 1)) + (C_外れた対の割合 / l_結果.Length);
            }

            return l_結果;
        }

        /// <summary>
        /// 1 か所をまたぐ対の、見込みと実際を数える
        /// </summary>
        /// <param name="p_窓">窓</param>
        /// <param name="p_始まり">所の始まり</param>
        /// <param name="p_終わり">所の終わり (含まない)</param>
        /// <param name="p_分布">断片長の分布</param>
        /// <param name="p_相方の割合">相方も置ける割合</param>
        /// <returns>見込みと実際</returns>
        private static 数え Get_数え(窓 p_窓, int p_始まり, int p_終わり, double[] p_分布, double p_相方の割合)
        {
            // 両方の目印が所の外にある対だけを、またぐ対とみる。余分に書いた所では断片長の上限より遠く見えるので、ずれの上限だけ広く取る
            var l_上限 = Math.Min(C_窓の片側, p_分布.Length - 1 + C_ずれの上限);
            // 距離 → 周りのリードの頭のうち、その距離に置ける相手の位置があるものの数
            var (l_左の頭, l_右の頭) = (new double[l_上限 + 1], new double[l_上限 + 1]);
            for (var l_始め = Math.Max(0, p_始まり - l_上限); l_始め <= p_始まり - C_目印の長さ; l_始め++)
            {
                for (var l_長さ = p_終わり + C_目印の長さ - l_始め; p_窓.A_順の頭[l_始め] > 0 && l_長さ <= l_上限 && l_始め + l_長さ <= p_窓.A_長さ; l_長さ++)
                {
                    l_左の頭[l_長さ] += p_窓.A_Is置ける[l_始め + l_長さ - C_目印の長さ] ? p_窓.A_順の頭[l_始め] : 0;
                }
            }

            for (var l_終わり = p_終わり + C_目印の長さ; l_終わり <= Math.Min(p_窓.A_長さ, p_終わり + l_上限); l_終わり++)
            {
                for (var l_長さ = l_終わり - p_始まり + C_目印の長さ; p_窓.A_逆の頭[l_終わり] > 0 && l_長さ <= l_上限 && l_長さ <= l_終わり; l_長さ++)
                {
                    l_右の頭[l_長さ] += p_窓.A_Is置ける[l_終わり - l_長さ] ? p_窓.A_逆の頭[l_終わり] : 0;
                }
            }

            var l_数 = new int[l_上限 + 1];
            var (l_実際, l_種類) = (0, 0);
            for (var l_番 = Get_最初の番(p_窓.A_対群, p_始まり - l_上限); l_番 < p_窓.A_対群.Count && p_窓.A_対群[l_番].A_始め <= p_始まり - C_目印の長さ; l_番++)
            {
                var (l_始め, l_終わり, l_組数) = p_窓.A_対群[l_番];
                if (l_終わり >= p_終わり + C_目印の長さ && l_終わり - l_始め <= l_上限)
                {
                    l_数[l_終わり - l_始め] += l_組数;
                    l_実際 += l_組数;
                    l_種類++;
                }
            }

            // 片側だけ深いときは、浅い側の見込みを使う
            var l_見込み = p_相方の割合 * Math.Min(l_左の頭.Zip(p_分布, static (x, y) => x * y).Sum(), l_右の頭.Zip(p_分布, static (x, y) => x * y).Sum());
            return new 数え(l_見込み, l_実際, l_種類, [.. l_左の頭.Zip(l_右の頭, (x, y) => p_相方の割合 * 0.5D * (x + y))], l_数);
        }

        /// <summary>
        /// 所へ向かって読むリードの、相方がどこにも置けない割合が、塩基が欠けているとしたときの見込みに近いか (欠けていないとしたときの見込みと比べる)
        /// </summary>
        /// <param name="p_窓">窓</param>
        /// <param name="p_位置">欠けているとみる位置</param>
        /// <param name="p_欠け">欠けているとみる塩基数</param>
        /// <param name="p_分布">断片長の分布</param>
        /// <param name="p_相方の割合">相方も置ける割合</param>
        /// <returns>欠けているとしたほうがよく合うか</returns>
        private static bool Is相方が欠けた所に落ちる(窓 p_窓, int p_位置, int p_欠け, double[] p_分布, double p_相方の割合)
        {
            var (l_頭, l_片割れ, l_そのまま, l_欠けたとき) = (0D, 0D, 0D, 0D);
            for (var l_始め = Math.Max(0, p_位置 - p_分布.Length + 1); l_始め <= p_位置 - C_目印の長さ; l_始め++)
            {
                V_足す(p_窓.A_順の頭[l_始め], p_窓.A_順の片割れ[l_始め], p_位置 - l_始め, x => l_始め + x - C_目印の長さ);
            }

            for (var l_終わり = p_位置 + C_目印の長さ; l_終わり <= Math.Min(p_窓.A_長さ, p_位置 + p_分布.Length - 1); l_終わり++)
            {
                V_足す(p_窓.A_逆の頭[l_終わり], p_窓.A_逆の片割れ[l_終わり], l_終わり - p_位置, x => l_終わり - x);
            }

            if (l_頭 == 0D)
            {
                return false;
            }

            var (l_低い, l_高い) = (Get_率(l_そのまま), Get_率(l_欠けたとき));
            return (l_片割れ * Math.Log(l_高い / l_低い)) + ((l_頭 - l_片割れ) * Math.Log((1D - l_高い) / (1D - l_低い))) > 0D;

            double Get_率(double p_置ける和)
            {
                return Math.Clamp(1D - (p_相方の割合 * p_置ける和 / l_頭), 0.001D, 0.999D);
            }

            // 頭から所までの長さより短い断片の相方は手前に、欠けの分を足した長さより長い断片の相方は向こう側に置ける
            void V_足す(int p_頭の数, int p_片割れの数, int p_所まで, Func<int, int> p_相方の位置)
            {
                if (p_頭の数 == 0)
                {
                    return;
                }

                l_頭 += p_頭の数;
                l_片割れ += p_片割れの数;
                for (var l_長さ = C_目印の長さ; l_長さ < p_分布.Length; l_長さ++)
                {
                    l_そのまま += Is置ける(p_相方の位置(l_長さ)) ? p_頭の数 * p_分布[l_長さ] : 0D;
                    l_欠けたとき += (l_長さ <= p_所まで && Is置ける(p_相方の位置(l_長さ))) || (l_長さ >= p_所まで + p_欠け + C_目印の長さ && Is置ける(p_相方の位置(l_長さ - p_欠け))) ? p_頭の数 * p_分布[l_長さ] : 0D;
                }
            }

            bool Is置ける(int p_場所)
            {
                return p_場所 >= 0 && p_場所 + C_目印の長さ <= p_窓.A_長さ && p_窓.A_Is置ける[p_場所];
            }
        }

        /// <summary>
        /// 繋いでいない所で、またぐ対の数が見込みからどれだけ動くかを測る
        /// </summary>
        /// <param name="p_数え群">繋いでいない所</param>
        /// <param name="p_ならした分布">ならした断片長の分布</param>
        /// <returns>実際と見込みの比の対数の、中央値と分散 (たまたまの数の揺れは除く)</returns>
        private static (double A_中央, double A_分散) Get_数の揺れ(数え[] p_数え群, double[] p_ならした分布)
        {
            var l_比群 = p_数え群.Select(x => (A_比: Math.Log(x.A_実際 / Get_見込みの数(x, p_ならした分布, 0)), A_たまたま: 1D / x.A_種類)).ToList();
            var l_中央 = Get_中央値(l_比群.Select(static x => x.A_比));
            var l_幅 = C_中央値の偏差から標準偏差へ * Get_中央値(l_比群.Select(x => Math.Abs(x.A_比 - l_中央)));
            return (l_中央, Math.Max(0D, (l_幅 * l_幅) - Get_中央値(l_比群.Select(static x => x.A_たまたま))));
        }

        /// <summary>
        /// ずれがあるとしたときの、またぐ対の数の見込み
        /// </summary>
        /// <param name="p_数え">数えた所</param>
        /// <param name="p_ならした分布">ならした断片長の分布</param>
        /// <param name="p_ずれ">ずれ</param>
        /// <returns>見込み</returns>
        private static double Get_見込みの数(数え p_数え, double[] p_ならした分布, int p_ずれ)
        {
            var l_和 = 0D;
            for (var l_長さ = C_目印の長さ; l_長さ < p_数え.A_頭.Length; l_長さ++)
            {
                l_和 += p_数え.A_頭[l_長さ] * p_ならした分布[Math.Max(0, l_長さ - p_ずれ)];
            }

            return l_和;
        }

        /// <summary>
        /// 1 か所の長さのずれを、またぐ対の数と距離の分布から見積もる
        /// </summary>
        /// <remarks>
        /// 組んだ距離からずれを引くと、本当の断片長になる。距離の分布は多項分布、数は対数の正規分布とみて、数の揺れが大きい試料ほど数を軽くみる。
        /// 同じ断片の写しは別々の証拠にならないので、位置の種類の割合だけ割り引く。
        /// </remarks>
        /// <param name="p_数え">数えた所 (対が 1 組以上)</param>
        /// <param name="p_ならした分布">ならした断片長の分布</param>
        /// <param name="p_数の揺れ">繋いでいない所での、数の動き</param>
        /// <returns>見積もり</returns>
        private static 見積もり Get_見積もり(数え p_数え, double[] p_ならした分布, (double A_中央, double A_分散) p_数の揺れ)
        {
            var l_写し = (double)p_数え.A_実際 / p_数え.A_種類;
            var l_対数 = p_ならした分布.Select(static x => Math.Log(x)).ToArray();
            var l_尤度群 = new double[(2 * C_ずれの上限 / C_ずれの刻み) + 1];
            for (var l_番 = 0; l_番 < l_尤度群.Length; l_番++)
            {
                var l_ずれ = (l_番 * C_ずれの刻み) - C_ずれの上限;
                var l_見込み = Get_見込みの数(p_数え, p_ならした分布, l_ずれ);
                var l_形 = -p_数え.A_実際 * Math.Log(l_見込み);
                for (var l_長さ = C_目印の長さ; l_長さ < p_数え.A_数.Length; l_長さ++)
                {
                    l_形 += p_数え.A_数[l_長さ] == 0 ? 0D : p_数え.A_数[l_長さ] * l_対数[Math.Max(0, l_長さ - l_ずれ)];
                }

                var l_数の差 = Math.Log(p_数え.A_実際 / l_見込み) - p_数の揺れ.A_中央;
                var l_分散 = p_数の揺れ.A_分散 + (l_写し / l_見込み);
                l_尤度群[l_番] = (l_形 / l_写し) - (l_数の差 * l_数の差 / (2D * l_分散)) - (0.5D * Math.Log(l_分散));
            }

            var l_最大 = l_尤度群.Max();
            return new 見積もり((Array.IndexOf(l_尤度群, l_最大) * C_ずれの刻み) - C_ずれの上限, l_尤度群.Count(x => x >= l_最大 - 0.5D) * C_ずれの刻み / 2D, l_尤度群);
        }

        /// <summary>
        /// 見積もりの幅では説明できない、試料に残るずれの揺れ
        /// </summary>
        /// <param name="p_見積もり群">繋いでいない所の見積もり</param>
        /// <param name="p_真ん中">ずれの中央値</param>
        /// <returns>標準偏差に当たる値 (外れ具合の中央値が正規分布と同じになる大きさ。幅だけで足りれば 0)</returns>
        private static double Get_残る揺れ(見積もり[] p_見積もり群, int p_真ん中)
        {
            var (l_下, l_上) = (0D, (double)C_ずれの上限);
            for (var l_回 = 0; l_回 < 20; l_回++)
            {
                var l_中 = (l_下 + l_上) / 2D;
                var l_具合 = Get_中央値(p_見積もり群.Select(x => Math.Abs(x.A_ずれ - p_真ん中) / Math.Sqrt((l_中 * l_中) + (x.A_幅 * x.A_幅))));
                (l_下, l_上) = l_具合 * C_中央値の偏差から標準偏差へ > 1D ? (l_中, l_上) : (l_下, l_中);
            }

            return l_下;
        }

        /// <summary>
        /// 中央値
        /// </summary>
        /// <param name="p_値群">値 (1 つ以上)</param>
        /// <returns>小さいほうから数えて真ん中の値</returns>
        private static double Get_中央値(IEnumerable<double> p_値群)
        {
            var l_並び = p_値群.Order().ToList();
            return l_並び[l_並び.Count / 2];
        }

        /// <summary>
        /// 始まりが下限以上の、最初の対の番号
        /// </summary>
        /// <param name="p_対群">始まりの順に並んだ対</param>
        /// <param name="p_下限">始まりの下限</param>
        /// <returns>番号 (なければ対の数)</returns>
        private static int Get_最初の番(List<(int A_始め, int A_終わり, int A_数)> p_対群, int p_下限)
        {
            var (l_下, l_上) = (0, p_対群.Count);
            while (l_下 < l_上)
            {
                var l_中 = (l_下 + l_上) / 2;
                (l_下, l_上) = p_対群[l_中].A_始め < p_下限 ? (l_中 + 1, l_上) : (l_下, l_中);
            }

            return l_下;
        }

        /// <summary>
        /// 重みつきの分位
        /// </summary>
        /// <param name="p_重み">添字の値ごとの重み</param>
        /// <param name="p_割合">小さいほうからの割合</param>
        /// <returns>重みの累計が割合に届く最初の添字</returns>
        private static int Get_分位(double[] p_重み, double p_割合)
        {
            var l_目標 = p_割合 * p_重み.Sum();
            var l_累計 = 0D;
            for (var l_値 = 0; l_値 < p_重み.Length; l_値++)
            {
                l_累計 += p_重み[l_値];
                if (l_累計 >= l_目標 && l_累計 > 0D)
                {
                    return l_値;
                }
            }

            return p_重み.Length - 1;
        }

        #endregion
    }
}
