using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 宿主やベクター由来と疑われる配列に印を付ける (捨てない)
    /// </summary>
    /// <remarks>
    /// 単離したウイルスの試料では、読みの大半がウイルスの本体から来る。宿主のゲノムやベクターの混入は浅く、本体とグラフで繋がらない小さな断片になる。
    /// 外部のデータベースは使わず、間引く前の深さとグラフ上の繋がりだけで決める。
    /// - 書き出す配列を、k-1 塩基の重なりで繋がる成分に分け、リードの始まりの総数が最も多い成分を本体とする
    /// - 深さはリードの始まりの密度 (始まりの数 / 錨を置ける位置の数) で測り、本体の窓ごとの密度の中央値に対する比を相対深さとする
    ///   (潰れた反復・末端反復の 2 倍・高コピーの小さな環が平均を押し上げないよう、中央値を使う)
    /// - 本体と繋がらず、成分としても配列としても相対深さが C_浅さの上限 未満なら混入の疑いとする
    ///   長い成分 (C_長い成分の長さ 以上、または本体の C_長い成分の割合 以上) は、低被覆で切れた本体の断片かもしれないので C_長い成分の浅さの上限 未満に絞る
    /// - 本体より長い成分、C_判定する長さの下限 未満の配列、見込みの始まりが C_判定に要る始まり 未満の配列には印を付けない
    /// - 本体の成分が、C_判定する長さの下限 以上の配列の総長の C_本体の割合の下限 に満たなければ、本体より極端に浅い (相対深さ C_極端な浅さの上限 未満の) 配列にだけ印を付ける
    ///   (本体が多くの断片に切れていると、本体の成分の深さが基準にならず、浅く出た本体の断片に印が付いてしまうため。38 bp のリードの SPO1 で起きた)
    /// 深い別成分 (ベクター、プラスミド、サテライトかもしれない) には印を付けず、成分の番号と相対深さだけを書く。
    ///
    /// 分節ゲノム (インフルエンザ、phi6 など) では、分節どうしが繋がらず別の成分になる。そこで本体を 1 つの成分ではなく「本体グループ」とする。
    /// - 種: リードの始まりが最も多い成分 (C_グループに入る長さ 以上)
    /// - グループ: 種の深さの 1/C_グループの深さの幅 倍から C_グループの深さの幅 倍に入る、C_グループに入る長さ 以上の成分 (繋がっていなくてよい)。
    ///   種から順に近い成分を繋いでいく方法は、宿主の断片が鎖のように入り込むので使わない
    /// - 足した成分が C_グループに足す成分の上限 を超えるか、足した長さが C_グループに足す長さの上限 を超えれば、深さの近い断片が多すぎる (宿主らしい) として種だけに戻す
    /// - 宿主が読みの大半を占める試料: 種の深さの 1/2 倍から 2 倍に入る成分の総長が C_背景の総長 以上なら細胞の大きさの背景とみなし、
    ///   種の C_背景より深い倍率 倍以上の深さの成分が合わせて C_深い少数派の総長 以上あれば、その中でリードの始まりが最も多いものを種にし直す
    ///   (このときは本体グループの総長の割合で判定を見送らない)
    /// 相対深さの基準は本体グループの窓の密度の中央値とする。分節の数は成分の数と一致しない (1 つの分節が切れて複数の成分になる) ので、分節とは書かない。
    /// </remarks>
    internal static class ContaminationMarker
    {
        #region 定数

        /// <summary>
        /// 深さを測る窓の幅 (錨を置ける位置の数)
        /// </summary>
        public const int C_窓の幅 = 500;

        /// <summary>
        /// 中央値に使う窓の数の下限 (足りなければ全体の密度を使う)
        /// </summary>
        public const int C_中央値に要る窓の数 = 3;

        /// <summary>
        /// 混入の疑いとする相対深さの上限
        /// </summary>
        public const double C_浅さの上限 = 0.5D;

        /// <summary>
        /// 長い成分を混入の疑いとする相対深さの上限
        /// </summary>
        public const double C_長い成分の浅さの上限 = 0.2D;

        /// <summary>
        /// 長い成分とみなす総長 (塩基)
        /// </summary>
        public const int C_長い成分の長さ = 5_000;

        /// <summary>
        /// 長い成分とみなす、本体の総長に対する割合
        /// </summary>
        public const double C_長い成分の割合 = 0.1D;

        /// <summary>
        /// 判定する配列の長さの下限 (塩基)
        /// </summary>
        public const int C_判定する長さの下限 = 200;

        /// <summary>
        /// 判定に要る、本体の深さで見込んだ始まりの数
        /// </summary>
        public const double C_判定に要る始まり = 50D;

        /// <summary>
        /// 判定するのに要る、本体の成分の総長の割合 (C_判定する長さの下限 以上の配列の総長に対して)
        /// </summary>
        public const double C_本体の割合の下限 = 0.5D;

        /// <summary>
        /// 本体の成分が全体の半分に満たないときに、混入の疑いとする相対深さの上限
        /// </summary>
        /// <remarks>
        /// 本体が断片に切れた SPO1 (38 bp のリード) では、本体の断片の相対深さは 0.07 以上だった。
        /// 宿主の RNA が多いインフルエンザ PR8 では、参照に当たらない 1,000 本あまりのほとんどが 0.03 未満だった。
        /// </remarks>
        public const double C_極端な浅さの上限 = 0.03D;

        /// <summary>
        /// 警告する深い別成分の相対深さの下限
        /// </summary>
        public const double C_深い別成分の深さ = 3D;

        /// <summary>
        /// 警告する深い別成分の総長の下限 (塩基)
        /// </summary>
        public const int C_深い別成分の長さ = 1_000;

        /// <summary>
        /// 本体グループに入れる成分の総長の下限 (塩基)
        /// </summary>
        public const int C_グループに入る長さ = 500;

        /// <summary>
        /// 本体グループに入れる深さの幅 (種の深さの何倍までか、逆数で浅い側)
        /// </summary>
        public const double C_グループの深さの幅 = 5D;

        /// <summary>
        /// 本体グループに足す成分の数の上限 (超えれば種だけに戻す)
        /// </summary>
        public const int C_グループに足す成分の上限 = 40;

        /// <summary>
        /// 本体グループに足す成分の総長の上限 (塩基、超えれば種だけに戻す)
        /// </summary>
        public const long C_グループに足す長さの上限 = 40_000L;

        /// <summary>
        /// 細胞の大きさの背景 (宿主のゲノム) とみなす、種と深さの近い成分の総長 (塩基)
        /// </summary>
        public const long C_背景の総長 = 1_000_000L;

        /// <summary>
        /// 背景の幅 (種の深さの何倍までを背景と同じ深さとみるか、逆数で浅い側)
        /// </summary>
        public const double C_背景の深さの幅 = 2D;

        /// <summary>
        /// 背景より深い少数派を本体とみなす深さの倍率
        /// </summary>
        public const double C_背景より深い倍率 = 3D;

        /// <summary>
        /// 本体とみなす深い少数派の総長の下限 (塩基)
        /// </summary>
        public const long C_深い少数派の総長 = 1_000L;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列ごとに、成分の番号・相対深さ・混入の疑いを決める
        /// </summary>
        /// <param name="p_unitig群">unitig (環は 1 周と k-1 塩基の重なりつきのまま、成分を決めるのに使う)</param>
        /// <param name="p_長さ群">配列ごとの長さ (環は 1 周)</param>
        /// <param name="p_始まり群">配列ごとのリードの始まり (元のリード)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>配列ごとの判定 (入力と同じ並び)</returns>
        public static List<混入の判定> Get_判定群(IReadOnlyList<string> p_unitig群, IReadOnlyList<int> p_長さ群, IReadOnlyList<リードの始まり> p_始まり群, int p_k長)
        {
            var l_数 = p_unitig群.Count;
            if (l_数 == 0)
            {
                return [];
            }

            var l_成分 = Get_成分(p_unitig群, p_k長);
            var l_成分の始まり = new Dictionary<int, long>();
            var l_成分の位置数 = new Dictionary<int, long>();
            var l_成分の長さ = new Dictionary<int, long>();
            for (var l_番号 = 0; l_番号 < l_数; l_番号++)
            {
                var l_c = l_成分[l_番号];
                l_成分の始まり[l_c] = l_成分の始まり.GetValueOrDefault(l_c) + p_始まり群[l_番号].A_総数;
                l_成分の位置数[l_c] = l_成分の位置数.GetValueOrDefault(l_c) + p_始まり群[l_番号].A_置ける位置数;
                l_成分の長さ[l_c] = l_成分の長さ.GetValueOrDefault(l_c) + p_長さ群[l_番号];
            }

            var l_本体 = l_成分の始まり.OrderByDescending(static x => x.Value).ThenBy(static x => x.Key).First().Key;
            var l_成分の深さ = l_成分の始まり.Keys.ToDictionary(x => x, x => Get_群の深さ([x], l_成分, p_始まり群, l_成分の始まり, l_成分の位置数));
            var (l_種, l_グループ, l_Is背景) = Get_本体グループ(l_本体, l_成分の始まり, l_成分の長さ, l_成分の深さ);
            l_本体 = l_種;
            var l_グループの長さ = l_グループ.Sum(x => l_成分の長さ[x]);
            var l_基準 = Get_群の深さ(l_グループ, l_成分, p_始まり群, l_成分の始まり, l_成分の位置数);
            var l_番号の付け替え = new Dictionary<int, int> { [l_本体] = 1 };
            foreach (var l_c in l_成分)
            {
                if (!l_番号の付け替え.ContainsKey(l_c))
                {
                    l_番号の付け替え[l_c] = l_番号の付け替え.Count + 1;
                }
            }

            if (!l_Is背景 && l_グループ.Count == 1 && l_成分の長さ.Any(x => x.Key != l_本体 && x.Value > l_成分の長さ[l_本体]))
            {
                Logger.V_出力(メッセージID.本体が最長でない, l_成分の長さ[l_本体]);
            }

            var l_判定する総長 = Enumerable.Range(0, l_数).Where(x => p_長さ群[x] >= C_判定する長さの下限).Sum(x => (long)p_長さ群[x]);
            var l_本体の判定する長さ = Enumerable.Range(0, l_数).Where(x => l_グループ.Contains(l_成分[x]) && p_長さ群[x] >= C_判定する長さの下限).Sum(x => (long)p_長さ群[x]);
            var l_Is判定する = l_Is背景 || l_本体の判定する長さ >= C_本体の割合の下限 * l_判定する総長;
            if (!l_Is判定する)
            {
                Logger.V_出力(メッセージID.混入の判定を見送った, l_本体の判定する長さ, l_判定する総長, C_極端な浅さの上限);
            }

            List<混入の判定> l_結果 = [];
            for (var l_番号 = 0; l_番号 < l_数; l_番号++)
            {
                var l_c = l_成分[l_番号];
                var l_密度 = Get_密度(p_始まり群[l_番号]);
                double? l_相対 = l_基準 > 0D && l_密度 is { } l_d ? l_d / l_基準 : null;
                var l_成分の相対 = l_基準 > 0D && l_成分の位置数[l_c] > 0 ? (double)l_成分の始まり[l_c] / l_成分の位置数[l_c] / l_基準 : double.NaN;
                var l_Is長い = l_成分の長さ[l_c] >= C_長い成分の長さ || l_成分の長さ[l_c] >= C_長い成分の割合 * l_グループの長さ;
                var l_上限 = !l_Is判定する ? C_極端な浅さの上限 : l_Is長い ? C_長い成分の浅さの上限 : C_浅さの上限;
                var l_Is疑い = true
                    && !l_グループ.Contains(l_c)
                    && (l_Is背景 || l_成分の長さ[l_c] <= l_グループの長さ)
                    && p_長さ群[l_番号] >= C_判定する長さの下限
                    && l_基準 * p_始まり群[l_番号].A_置ける位置数 >= C_判定に要る始まり
                    && l_相対 < l_上限
                    && l_成分の相対 < l_上限;
                l_結果.Add(new 混入の判定(l_番号の付け替え[l_c], l_相対, l_Is疑い, l_グループ.Count > 1 && l_グループ.Contains(l_c)));
            }

            foreach (var l_c in l_成分.Distinct())
            {
                if (!l_グループ.Contains(l_c) && l_成分の長さ[l_c] >= C_深い別成分の長さ && l_基準 > 0D && l_成分の位置数[l_c] > 0 && (double)l_成分の始まり[l_c] / l_成分の位置数[l_c] / l_基準 >= C_深い別成分の深さ)
                {
                    Logger.V_出力(メッセージID.深い別成分, l_番号の付け替え[l_c], l_成分の長さ[l_c], (double)l_成分の始まり[l_c] / l_成分の位置数[l_c] / l_基準);
                }
            }

            var l_疑いの数 = l_結果.Count(static x => x.A_Is混入の疑い);
            if (l_疑いの数 > 0)
            {
                Logger.V_出力(メッセージID.混入の疑い, l_疑いの数);
            }

            return l_結果;
        }

        /// <summary>
        /// 1 本の配列の深さ (リードの始まりの密度)。窓が足りれば窓ごとの密度の中央値、足りなければ全体の密度
        /// </summary>
        /// <param name="p_始まり">リードの始まり</param>
        /// <returns>1 位置あたりの始まりの数 (錨を置ける位置がなければ null)</returns>
        public static double? Get_密度(リードの始まり p_始まり)
        {
            var l_窓 = Get_窓の密度(p_始まり).ToList();
            if (l_窓.Count >= C_中央値に要る窓の数)
            {
                return Get_中央値(l_窓);
            }

            var l_位置数 = p_始まり.A_置ける位置数;
            return l_位置数 > 0 ? (double)p_始まり.A_総数 / l_位置数 : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種から本体グループを決める (宿主が読みの大半を占めれば、深い少数派へ種を移す)
        /// </summary>
        /// <param name="p_種">リードの始まりが最も多い成分</param>
        /// <param name="p_成分の始まり">成分ごとのリードの始まりの総数</param>
        /// <param name="p_成分の長さ">成分ごとの総長</param>
        /// <param name="p_成分の深さ">成分ごとの深さ</param>
        /// <returns>種、本体グループの成分 (種を含む)、宿主の背景を見つけて種を移したか</returns>
        private static (int A_種, HashSet<int> A_グループ, bool A_Is背景) Get_本体グループ(int p_種, Dictionary<int, long> p_成分の始まり, Dictionary<int, long> p_成分の長さ, Dictionary<int, double> p_成分の深さ)
        {
            var l_候補 = p_成分の長さ.Where(x => x.Value >= C_グループに入る長さ && p_成分の深さ[x.Key] > 0D).Select(x => x.Key).ToList();
            var l_種 = p_種;
            var l_Is背景 = false;
            var l_種の深さ = p_成分の深さ[l_種];
            if (l_種の深さ <= 0D || !l_候補.Contains(l_種))
            {
                return (l_種, [l_種], false);
            }

            var l_背景 = l_候補.Where(x => Is幅に入る(p_成分の深さ[x], l_種の深さ, C_背景の深さの幅)).ToList();
            var l_背景の長さ = l_背景.Sum(x => p_成分の長さ[x]);
            if (l_背景の長さ >= C_背景の総長)
            {
                var l_深い = l_候補.Where(x => p_成分の深さ[x] >= C_背景より深い倍率 * l_種の深さ).ToList();
                if (l_深い.Sum(x => p_成分の長さ[x]) >= C_深い少数派の総長)
                {
                    l_種 = l_深い.OrderByDescending(x => p_成分の始まり[x]).ThenBy(x => x).First();
                    l_Is背景 = true;
                    Logger.V_出力(メッセージID.背景から本体を移した, l_背景.Count, l_背景の長さ, p_成分の深さ[l_種] / l_種の深さ);
                    l_種の深さ = p_成分の深さ[l_種];
                }
                else
                {
                    Logger.V_出力(メッセージID.背景だけ, l_背景.Count, l_背景の長さ);
                }
            }

            var l_グループ = l_候補.Where(x => Is幅に入る(p_成分の深さ[x], l_種の深さ, C_グループの深さの幅) && (!l_Is背景 || !l_背景.Contains(x))).ToHashSet();
            _ = l_グループ.Add(l_種);
            var l_足した長さ = l_グループ.Where(x => x != l_種).Sum(x => p_成分の長さ[x]);
            if (l_グループ.Count - 1 > C_グループに足す成分の上限 || l_足した長さ > C_グループに足す長さの上限)
            {
                Logger.V_出力(メッセージID.本体グループが多すぎる, l_グループ.Count - 1, l_足した長さ);
                return (l_種, [l_種], l_Is背景);
            }

            if (l_グループ.Count > 1)
            {
                var l_深さ群 = l_グループ.Select(x => p_成分の深さ[x] / l_種の深さ).ToList();
                Logger.V_出力(メッセージID.本体グループ, l_グループ.Count, l_グループ.Sum(x => p_成分の長さ[x]), l_深さ群.Min(), l_深さ群.Max());
            }

            return (l_種, l_グループ, l_Is背景);
        }

        /// <summary>
        /// 値が、基準の 1/幅 倍から 幅 倍に入るか
        /// </summary>
        /// <param name="p_値">値</param>
        /// <param name="p_基準">基準</param>
        /// <param name="p_幅">幅 (倍)</param>
        /// <returns>入れば真</returns>
        private static bool Is幅に入る(double p_値, double p_基準, double p_幅)
        {
            return p_値 >= p_基準 / p_幅 && p_値 <= p_基準 * p_幅;
        }

        /// <summary>
        /// 成分の集まりの深さ (窓が足りれば窓ごとの密度の中央値、足りなければ全体の密度)
        /// </summary>
        /// <param name="p_成分群">成分の代表</param>
        /// <param name="p_成分">配列ごとの成分の代表</param>
        /// <param name="p_始まり群">配列ごとのリードの始まり</param>
        /// <param name="p_成分の始まり">成分ごとのリードの始まりの総数</param>
        /// <param name="p_成分の位置数">成分ごとの錨を置ける位置の数</param>
        /// <returns>1 位置あたりの始まりの数</returns>
        private static double Get_群の深さ(IReadOnlyCollection<int> p_成分群, int[] p_成分, IReadOnlyList<リードの始まり> p_始まり群, Dictionary<int, long> p_成分の始まり, Dictionary<int, long> p_成分の位置数)
        {
            var l_窓 = Enumerable.Range(0, p_成分.Length).Where(x => p_成分群.Contains(p_成分[x])).SelectMany(x => Get_窓の密度(p_始まり群[x])).ToList();
            if (l_窓.Count >= C_中央値に要る窓の数)
            {
                return Get_中央値(l_窓);
            }

            var l_位置数 = p_成分群.Sum(x => p_成分の位置数[x]);
            return l_位置数 > 0 ? (double)p_成分群.Sum(x => p_成分の始まり[x]) / l_位置数 : 0D;
        }

        /// <summary>
        /// 錨を置ける位置を C_窓の幅 ずつ区切った窓ごとの密度 (最後の半端な窓は、幅の半分以上あれば使う)
        /// </summary>
        /// <param name="p_始まり">リードの始まり</param>
        /// <returns>窓ごとの、1 位置あたりの始まりの数</returns>
        private static IEnumerable<double> Get_窓の密度(リードの始まり p_始まり)
        {
            var l_位置数 = 0;
            var l_和 = 0L;
            for (var l_位置 = 0; l_位置 < p_始まり.A_Is錨を置ける.Length; l_位置++)
            {
                l_和 += p_始まり.A_順鎖[l_位置] + p_始まり.A_逆鎖[l_位置];
                if (p_始まり.A_Is錨を置ける[l_位置])
                {
                    l_位置数++;
                }

                if (l_位置数 == C_窓の幅)
                {
                    yield return (double)l_和 / l_位置数;
                    l_位置数 = 0;
                    l_和 = 0L;
                }
            }

            if (l_位置数 * 2 >= C_窓の幅)
            {
                yield return (double)l_和 / l_位置数;
            }
        }

        /// <summary>
        /// 中央値
        /// </summary>
        /// <param name="p_値群">値</param>
        /// <returns>中央値</returns>
        private static double Get_中央値(IReadOnlyCollection<double> p_値群)
        {
            var l_並べた = p_値群.Order().ToArray();
            return l_並べた.Length % 2 == 1 ? l_並べた[l_並べた.Length / 2] : (l_並べた[(l_並べた.Length / 2) - 1] + l_並べた[l_並べた.Length / 2]) / 2D;
        }

        /// <summary>
        /// k-1 塩基の重なり (どちらの向きでも) で繋がる unitig を同じ成分にまとめる
        /// </summary>
        /// <param name="p_unitig群">unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>unitig ごとの成分の代表 (入力の番号)</returns>
        private static int[] Get_成分(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_親 = Enumerable.Range(0, p_unitig群.Count).ToArray();
            var l_端 = new Dictionary<string, int>(StringComparer.Ordinal);
            for (var l_番号 = 0; l_番号 < p_unitig群.Count; l_番号++)
            {
                var l_配列 = p_unitig群[l_番号];
                if (l_配列.Length < p_k長 - 1)
                {
                    continue;
                }

                var l_逆 = Util.V_逆相補(l_配列);
                foreach (var l_重なり in new[] { l_配列[..(p_k長 - 1)], l_配列[^(p_k長 - 1)..], l_逆[..(p_k長 - 1)], l_逆[^(p_k長 - 1)..] })
                {
                    if (l_端.TryGetValue(l_重なり, out var l_既存))
                    {
                        V_つなぐ(l_親, l_番号, l_既存);
                    }
                    else
                    {
                        l_端[l_重なり] = l_番号;
                    }
                }
            }

            return [.. Enumerable.Range(0, p_unitig群.Count).Select(x => Get_根(l_親, x))];
        }

        /// <summary>
        /// 素集合の根
        /// </summary>
        /// <param name="p_親">親の並び</param>
        /// <param name="p_番号">番号</param>
        /// <returns>根の番号</returns>
        private static int Get_根(int[] p_親, int p_番号)
        {
            var l_番号 = p_番号;
            while (p_親[l_番号] != l_番号)
            {
                p_親[l_番号] = p_親[p_親[l_番号]];
                l_番号 = p_親[l_番号];
            }

            return l_番号;
        }

        /// <summary>
        /// 2 つの素集合を繋ぐ
        /// </summary>
        /// <param name="p_親">親の並び</param>
        /// <param name="p_a">番号</param>
        /// <param name="p_b">番号</param>
        private static void V_つなぐ(int[] p_親, int p_a, int p_b)
        {
            var l_a = Get_根(p_親, p_a);
            var l_b = Get_根(p_親, p_b);
            if (l_a != l_b)
            {
                p_親[Math.Max(l_a, l_b)] = Math.Min(l_a, l_b);
            }
        }

        #endregion
    }
}
