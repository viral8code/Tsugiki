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
    /// - 本体の成分が、C_判定する長さの下限 以上の配列の総長の C_本体の割合の下限 に満たなければ、どれにも印を付けない
    ///   (本体が多くの断片に切れていると、本体の成分の深さが基準にならず、浅く出た本体の断片に印が付いてしまうため。38 bp のリードの SPO1 で起きた)
    /// 深い別成分 (ベクター、プラスミド、サテライトかもしれない) には印を付けず、成分の番号と相対深さだけを書く。
    /// 分節ウイルスで深さの低い分節にも印が付きうるので、印は「疑い」に留める。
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
        /// 警告する深い別成分の相対深さの下限
        /// </summary>
        public const double C_深い別成分の深さ = 3D;

        /// <summary>
        /// 警告する深い別成分の総長の下限 (塩基)
        /// </summary>
        public const int C_深い別成分の長さ = 1_000;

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
            var l_本体の窓 = Enumerable.Range(0, l_数).Where(x => l_成分[x] == l_本体).SelectMany(x => Get_窓の密度(p_始まり群[x])).ToList();
            var l_基準 = l_本体の窓.Count >= C_中央値に要る窓の数 ? Get_中央値(l_本体の窓) : (l_成分の位置数[l_本体] > 0 ? (double)l_成分の始まり[l_本体] / l_成分の位置数[l_本体] : 0D);
            var l_番号の付け替え = new Dictionary<int, int> { [l_本体] = 1 };
            foreach (var l_c in l_成分)
            {
                if (!l_番号の付け替え.ContainsKey(l_c))
                {
                    l_番号の付け替え[l_c] = l_番号の付け替え.Count + 1;
                }
            }

            if (l_成分の長さ.Any(x => x.Key != l_本体 && x.Value > l_成分の長さ[l_本体]))
            {
                Logger.V_出力(メッセージID.本体が最長でない, l_成分の長さ[l_本体]);
            }

            var l_判定する総長 = Enumerable.Range(0, l_数).Where(x => p_長さ群[x] >= C_判定する長さの下限).Sum(x => (long)p_長さ群[x]);
            var l_本体の判定する長さ = Enumerable.Range(0, l_数).Where(x => l_成分[x] == l_本体 && p_長さ群[x] >= C_判定する長さの下限).Sum(x => (long)p_長さ群[x]);
            var l_Is判定する = l_本体の判定する長さ >= C_本体の割合の下限 * l_判定する総長;
            if (!l_Is判定する)
            {
                Logger.V_出力(メッセージID.混入の判定を見送った, l_本体の判定する長さ, l_判定する総長);
            }

            List<混入の判定> l_結果 = [];
            for (var l_番号 = 0; l_番号 < l_数; l_番号++)
            {
                var l_c = l_成分[l_番号];
                var l_密度 = Get_密度(p_始まり群[l_番号]);
                double? l_相対 = l_基準 > 0D && l_密度 is { } l_d ? l_d / l_基準 : null;
                var l_成分の相対 = l_基準 > 0D && l_成分の位置数[l_c] > 0 ? (double)l_成分の始まり[l_c] / l_成分の位置数[l_c] / l_基準 : double.NaN;
                var l_Is長い = l_成分の長さ[l_c] >= C_長い成分の長さ || l_成分の長さ[l_c] >= C_長い成分の割合 * l_成分の長さ[l_本体];
                var l_上限 = l_Is長い ? C_長い成分の浅さの上限 : C_浅さの上限;
                var l_Is疑い = l_Is判定する
                    && l_c != l_本体
                    && l_成分の長さ[l_c] <= l_成分の長さ[l_本体]
                    && p_長さ群[l_番号] >= C_判定する長さの下限
                    && l_基準 * p_始まり群[l_番号].A_置ける位置数 >= C_判定に要る始まり
                    && l_相対 < l_上限
                    && l_成分の相対 < l_上限;
                l_結果.Add(new 混入の判定(l_番号の付け替え[l_c], l_相対, l_Is疑い));
            }

            foreach (var l_c in l_成分.Distinct())
            {
                if (l_c != l_本体 && l_成分の長さ[l_c] >= C_深い別成分の長さ && l_基準 > 0D && l_成分の位置数[l_c] > 0 && (double)l_成分の始まり[l_c] / l_成分の位置数[l_c] / l_基準 >= C_深い別成分の深さ)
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
