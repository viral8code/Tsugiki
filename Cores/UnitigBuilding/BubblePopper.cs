using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 単純な泡 (同じ所で分かれて同じ所で合流する 2 本の短い道) を、読み誤りか本物の違い (準種や少数派の変異) かに分ける
    /// </summary>
    /// <remarks>
    /// 長いホモポリマー (G や C の連続) では、リードの読み誤りで連続の長さが 1 つずれ、本道の横に 1 塩基だけ短い (長い) 道ができる。
    /// 1 塩基の置換の読み誤りも、深い所では数回ずつ出て泡を作る。泡が残ると、本道が泡の両端で切れる。
    /// 泡の形は、入口が入 1・出 2、出口が入 2・出 1 で、2 本の道がどちらも 1 本の unitig のもの。
    /// 違いの種類は、ホモポリマー (C_ホモポリマーの最短 塩基以上) の長さの 1 塩基のずれ、1 塩基の置換 (どちらも道が 2k+1 塩基以下)、
    /// それ以外 (道が C_その他の泡の長さの倍率 k 塩基以下。少数側を残して通すときは C_通す泡の長さの倍率 k 塩基以下) に分ける。
    /// 深さは間引く前の元のリードで測る (呼び出し側が渡す)。
    /// 本物の違いとみるのは、浅い側が両鎖に同じくらいの割合で出て (片鎖に偏らない)、深さが C_変異の最小深さ 以上、
    /// 割合 (浅い / (深い + 浅い)) が C_変異の最小割合 以上のもの (6 から 9 塩基のホモポリマーの長さ違いは C_短いホモポリマーの変異の最小割合 以上)。
    /// 置換と短いホモポリマーの長さ違いで、本物の違いとみないものは、割合が下限より小さいか、片鎖に偏るか、
    /// 浅い側が深い側の C_置換の深さの比 倍 (ホモポリマーは C_短いホモポリマーの深さの比 倍) 以下なら読み誤りとして潰し、それ以外は泡のまま残す。
    /// 長いホモポリマー (C_長いホモポリマーの最短 塩基以上) の長さ違いは、本物の違いと読み誤りを見分けられないので、今までどおり深さの比で潰す。
    /// それ以外の違いの泡 (2 か所以上の置換など) は読み誤りとしては潰さない。
    /// 浅い道の k-mer を消すだけで辺は足さないので、別々の場所を繋ぐ誤結合は生まれない。
    /// </remarks>
    internal static class BubblePopper
    {
        #region 定数

        /// <summary>
        /// 長さのずれを読み誤りとみなすホモポリマーの最短の長さ (長い側で数える)
        /// </summary>
        public const int C_ホモポリマーの最短 = 6;

        /// <summary>
        /// 長さのずれの読み誤りが特に多い、長いホモポリマーの最短の長さ (長い側で数える)
        /// </summary>
        /// <remarks>
        /// slur09 の C の 11 連続では、元のリードの 3 割ほどが 10 か 12 に読まれていた (両鎖に出る)。
        /// </remarks>
        public const int C_長いホモポリマーの最短 = 10;

        /// <summary>
        /// 本物の違いの根拠が足りない 6 から 9 塩基のホモポリマーの長さ違いで、読み誤りとして潰す浅い側の深さの上限 (深い側に対する比)
        /// </summary>
        public const double C_短いホモポリマーの深さの比 = 0.5D;

        /// <summary>
        /// 本物の違いの根拠が足りない 1 塩基の置換で、読み誤りとして潰す浅い側の深さの上限 (深い側に対する比)
        /// </summary>
        public const double C_置換の深さの比 = 0.2D;

        /// <summary>
        /// 長いホモポリマーの長さ違いの泡で、浅い側の深さの上限 (深い側に対する比)
        /// </summary>
        public const double C_長いホモポリマーの深さの比 = 0.8D;

        /// <summary>
        /// 本物の違いとみる、浅い側の割合 (浅い / (深い + 浅い)) の下限
        /// </summary>
        /// <remarks>
        /// Illumina のランダムな置換誤りは、決まった 1 塩基への置換に絞ると 1% よりずっと少なく、
        /// 数 % を超える決まった誤り (GGC の後など) はほぼ片方の鎖に偏る (鎖の検査で落とす)。
        /// </remarks>
        public const double C_変異の最小割合 = Consts.変異の最小割合;

        /// <summary>
        /// 6 から 9 塩基のホモポリマーの長さ違いを本物の違いとみる、浅い側の割合の下限 (PCR のずれで数 % は出るため)
        /// </summary>
        public const double C_短いホモポリマーの変異の最小割合 = 0.10D;

        /// <summary>
        /// 本物の違いとみる、浅い側の深さ (両鎖の合計) の下限
        /// </summary>
        public const double C_変異の最小深さ = 10D;

        /// <summary>
        /// 浅い側と深い側の、順鎖の割合 (順鎖 / 両鎖) の差の許容 (これに 1/√浅い側の深さ を足す)
        /// </summary>
        public const double C_鎖の割合の許容 = 0.2D;

        /// <summary>
        /// 置換でもホモポリマーの長さ違いでもない泡の、道の長さの上限 (k の倍数。株の違いが k 以内の間隔で続くと、道が長くなる)
        /// </summary>
        /// <remarks>浅い側を消す所はこの長さまでを扱う (長い配列を消さないため)</remarks>
        public const int C_その他の泡の長さの倍率 = 10;

        /// <summary>
        /// 少数側を別の配列に残して通す泡の、道の長さの上限 (k の倍数)
        /// </summary>
        /// <remarks>株の違いが 3% を超えると、違いが k 以内の間隔で長く続き、道が数千塩基になる (T5 に近いファージ 2 種の混合で 5,900 塩基)。どちらの道も残すので、消す所より長く扱ってよい。
        /// ただし長い反復の 2 つのコピーの違いも同じ形になる (pandobh の 1.2 kb の反復で、正しく繋がる所を株の違いとして通した) ので、
        /// 外側が別々の場所へ分かれているものは、リード対で反復を解いた後まで待つ (Get_通す泡の候補)</remarks>
        public const int C_通す泡の長さの倍率 = 100;

        /// <summary>
        /// 道の長い泡 (C_その他の泡の長さの倍率 k 塩基を超えるもの) で、長い道が短い道の何倍までなら扱うか
        /// </summary>
        /// <remarks>株の違いで続く違いなら、2 本の道の長さは近い。大きく違うものは、挿入や、構造の違う形が混ざったもので、短い道を通すと本体から長い配列が抜ける (P1 で 179 塩基と 4,849 塩基)</remarks>
        public const int C_長い泡の長さの比の上限 = 4;

        /// <summary>
        /// 泡の外側の道が合流するかを見るとき、1 本の道からたどる配列の数の上限
        /// </summary>
        private const int C_合流を探す配列の上限 = 200;

        /// <summary>
        /// 鎖の偏りを比で見るとき、浅い側の鎖が見込みのこの倍未満なら片鎖とみる
        /// </summary>
        /// <remarks>0.3 にすると、割合が 0.25 以上の泡では、今の判定で片鎖なら比でも片鎖になる (比で見て新しく本物とみる違いは 0.25 未満に限られる)</remarks>
        public const double C_比で見る片鎖の比 = 0.3D;

        /// <summary>
        /// 鎖の偏りを比で見るとき、浅い側の鎖の深さがこれ未満なら片鎖とみる
        /// </summary>
        public const double C_比で見る片鎖の最小深さ = 3D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 形と違いの種類が合う泡の候補を集める (索引は変えない、深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_長さの倍率">道の長さの上限 (k の倍数)</param>
        /// <returns>泡の 2 本の道と違いの種類</returns>
        public static List<(string A_道1, string A_道2, 泡の種類 A_種類)> Get_泡の候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, int p_長さの倍率 = C_その他の泡の長さの倍率)
        {
            return Get_泡の候補(p_unitig群, p_索引.A_k長, p_長さの倍率);
        }

        /// <summary>
        /// 形と違いの種類が合う泡の候補を集める (深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_長さの倍率">道の長さの上限 (k の倍数)</param>
        /// <returns>泡の 2 本の道と違いの種類</returns>
        public static List<(string A_道1, string A_道2, 泡の種類 A_種類)> Get_泡の候補(IReadOnlyList<string> p_unitig群, int p_k長, int p_長さの倍率 = C_その他の泡の長さの倍率)
        {
            var l_k長 = p_k長;
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, l_k長);
            Dictionary<string, (string A_道1, string A_道2, 泡の種類 A_種類)> l_泡群 = new(StringComparer.Ordinal);
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > p_長さの倍率 * l_k長)
                {
                    continue;
                }

                foreach (var l_道1 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (Get_泡(l_始まり, l_道1, l_k長, p_長さの倍率 * l_k長) is { } l_泡)
                    {
                        // 同じ泡は両方の道から、両方の向きで見つかるので、2 本の正規向きの組で 1 つにまとめる
                        var l_鍵 = string.Join('|', new[] { UnitigBuilder.Get_正規向き(l_泡.A_道1), UnitigBuilder.Get_正規向き(l_泡.A_道2), }.Order(StringComparer.Ordinal));
                        l_泡群.TryAdd(l_鍵, l_泡);
                        break;
                    }
                }
            }

            return [.. l_泡群.OrderBy(x => x.Key, StringComparer.Ordinal).Select(x => x.Value)];
        }

        /// <summary>
        /// 少数側を残して通す泡の候補を集める (道の長いものは、反復のコピーの違いらしくないものだけ)
        /// </summary>
        /// <remarks>
        /// 株の違いなら、泡の外側の分かれ道も (絡んでいても) 先で 1 本に合流する。反復のコピーの違いなら、反復の外側で別々の場所へ分かれたままになる。
        /// そこで道の長い泡からは、続けて並ぶ泡を両側へたどり、泡でない分かれ道に着いたら、その先の道どうしが合流するかを見て、しなければ候補から外す。
        /// </remarks>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>泡の 2 本の道と違いの種類</returns>
        public static List<(string A_道1, string A_道2, 泡の種類 A_種類)> Get_通す泡の候補(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_候補 = Get_泡の候補(p_unitig群, p_k長, C_通す泡の長さの倍率);
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, p_k長);
            Dictionary<string, string> l_相手 = new(StringComparer.Ordinal);
            foreach (var (l_道1, l_道2, _) in l_候補)
            {
                l_相手[UnitigBuilder.Get_正規向き(l_道1)] = UnitigBuilder.Get_正規向き(l_道2);
                l_相手[UnitigBuilder.Get_正規向き(l_道2)] = UnitigBuilder.Get_正規向き(l_道1);
            }

            return [.. l_候補.Where(x => Math.Max(x.A_道1.Length, x.A_道2.Length) <= C_その他の泡の長さの倍率 * p_k長 || (Is先が分かれない(x.A_道1) && Is先が分かれない(Util.V_逆相補(x.A_道1))))];

            bool Is先が分かれない(string p_道)
            {
                HashSet<string> l_見た = new(StringComparer.Ordinal);
                var l_道 = p_道;
                while (l_見た.Add(UnitigBuilder.Get_正規向き(l_道)) && TipClipper.Get_続き(l_始まり, l_道, p_k長) is { Count: 1 } l_出口)
                {
                    var l_次 = TipClipper.Get_続き(l_始まり, l_出口[0], p_k長);
                    if (l_次.Count < 2)
                    {
                        return true;
                    }

                    if (l_次.Count > 2 || !string.Equals(l_相手.GetValueOrDefault(UnitigBuilder.Get_正規向き(l_次[0])), UnitigBuilder.Get_正規向き(l_次[1]), StringComparison.Ordinal))
                    {
                        return Is合流する(l_次);
                    }

                    l_道 = l_次[0];
                }

                return true;
            }

            // 道がどれも同じ配列を通るか。通らなければ、途切れる道を除いて見直す。途切れた道は、株の道のリードが足りない所かもしれず、別の場所へ続く証拠にならない。
            // どれも途切れるなら分からないので、合流しないとみる
            bool Is合流する(List<string> p_道群)
            {
                var l_先 = p_道群.Select(Get_届く配列).ToList();
                return Has共通(l_先) || Has共通([.. l_先.Where(static x => !x.A_Is途切れる)]);
            }

            static bool Has共通(List<(HashSet<string> A_届く, bool A_Is途切れる)> p_先)
            {
                return p_先.Count > 0 && p_先[0].A_届く.Any(x => p_先.All(y => y.A_届く.Contains(x)));
            }

            // 道から先へ、扱う泡の長さの上限までに始まる配列 (向きつき)
            (HashSet<string> A_届く, bool A_Is途切れる) Get_届く配列(string p_道)
            {
                HashSet<string> l_届く = new(StringComparer.Ordinal) { p_道, };
                PriorityQueue<string, int> l_待ち = new();
                l_待ち.Enqueue(p_道, 0);
                var l_先の長さ = 0;
                while (l_届く.Count < C_合流を探す配列の上限 && l_待ち.TryDequeue(out var l_今, out var l_距離))
                {
                    var l_次の距離 = l_距離 + l_今.Length - (p_k長 - 1);
                    l_先の長さ = Math.Max(l_先の長さ, l_次の距離);
                    if (l_次の距離 > C_通す泡の長さの倍率 * p_k長)
                    {
                        continue;
                    }

                    foreach (var l_続き in TipClipper.Get_続き(l_始まり, l_今, p_k長).Where(l_届く.Add))
                    {
                        l_待ち.Enqueue(l_続き, l_次の距離);
                    }
                }

                return (l_届く, l_待ち.Count == 0 && l_先の長さ <= C_通す泡の長さの倍率 * p_k長);
            }
        }

        /// <summary>
        /// 泡の 2 本の道の深さから、潰すかを決める
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <param name="p_種類">違いの種類</param>
        /// <param name="p_深さ1">道の深さ</param>
        /// <param name="p_深さ2">もう 1 本の道の深さ</param>
        /// <returns>潰すなら、その記録 (浅い側を消す)、潰さないなら null</returns>
        public static 潰した泡? Get_潰す泡(string p_道1, string p_道2, 泡の種類 p_種類, 鎖ごとの深さ p_深さ1, 鎖ごとの深さ p_深さ2)
        {
            if (Get_判定(p_道1, p_道2, p_種類, p_深さ1, p_深さ2) != 泡の判定.誤り)
            {
                return null;
            }

            var (l_深い, l_浅い, l_深い深さ, l_浅い深さ) = Get_深い順(p_道1, p_道2, p_深さ1, p_深さ2);
            return new 潰した泡(l_深い, l_浅い, p_種類, l_深い深さ.A_合計, l_浅い深さ.A_合計);
        }

        /// <summary>
        /// 泡の 2 本の道の深さから、読み誤りか本物の違いかを決める
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <param name="p_種類">違いの種類</param>
        /// <param name="p_深さ1">道の深さ</param>
        /// <param name="p_深さ2">もう 1 本の道の深さ</param>
        /// <returns>判定</returns>
        public static 泡の判定 Get_判定(string p_道1, string p_道2, 泡の種類 p_種類, 鎖ごとの深さ p_深さ1, 鎖ごとの深さ p_深さ2)
        {
            return Get_判定(p_道1, p_道2, p_種類, p_深さ1, p_深さ2, p_Is比で片鎖を見る: false);
        }

        /// <summary>
        /// 泡の 2 本の道の深さから、読み誤りか本物の違いかを決める (鎖の偏りを、深い側の鎖ごとの深さとの比でも見るか選ぶ)
        /// </summary>
        /// <remarks>
        /// 片鎖の判定 (鎖ごとの深さ.Is片鎖に偏る) は、浅い側のどちらかの鎖が深い側のその鎖の 1 割以下かを見るので、
        /// 割合が 1 割ほどより少ない違いは両鎖に釣り合って出ても片鎖とみなされる。比でも見るときは、それに加えて、
        /// 浅い側の合計を深い側の鎖の割合で分けた期待値に対し、どちらかの鎖が C_比で見る片鎖の比 倍未満か C_比で見る片鎖の最小深さ 未満のときだけ片鎖とする。
        /// 今の判定で片鎖にならない泡の扱いは変わらない。
        /// </remarks>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <param name="p_種類">違いの種類</param>
        /// <param name="p_深さ1">道の深さ</param>
        /// <param name="p_深さ2">もう 1 本の道の深さ</param>
        /// <param name="p_Is比で片鎖を見る">鎖の偏りを比でも見るか</param>
        /// <returns>判定</returns>
        public static 泡の判定 Get_判定(string p_道1, string p_道2, 泡の種類 p_種類, 鎖ごとの深さ p_深さ1, 鎖ごとの深さ p_深さ2, bool p_Is比で片鎖を見る)
        {
            var (l_深い, l_浅い, l_深い深さ, l_浅い深さ) = Get_深い順(p_道1, p_道2, p_深さ1, p_深さ2);
            var l_Is片鎖 = l_浅い深さ.Is片鎖に偏る(l_深い深さ) && (!p_Is比で片鎖を見る || Is比で片鎖に偏る(l_浅い深さ, l_深い深さ));
            if (p_種類 == 泡の種類.ホモポリマー && Get_ホモポリマーの長さ(l_深い, l_浅い) >= C_長いホモポリマーの最短)
            {
                // 長い連続の長さ違いは本物の違いと見分けられないので、今までどおり深さの比で潰す
                return l_浅い深さ.A_合計 <= C_長いホモポリマーの深さの比 * l_深い深さ.A_合計 || l_Is片鎖 ? 泡の判定.誤り
                    : Is変異の根拠(l_浅い深さ, l_深い深さ, C_変異の最小割合) ? 泡の判定.変異 : 泡の判定.不明;
            }

            var l_最小割合 = p_種類 == 泡の種類.ホモポリマー ? C_短いホモポリマーの変異の最小割合 : C_変異の最小割合;
            if (!l_Is片鎖 && Is変異の根拠(l_浅い深さ, l_深い深さ, l_最小割合))
            {
                return 泡の判定.変異;
            }

            if (p_種類 == 泡の種類.その他)
            {
                return 泡の判定.不明;
            }

            // 根拠が足りないとき (浅すぎる、鎖の割合がずれる)、割合が下限より小さいか、浅い側が深い側の決まった比以下なら読み誤りとして潰す。
            // それより多い違いは、本物かもしれないので消さずに泡のまま残す (深さの足りないデータで 5 割の違いを片方へ寄せないため)
            var l_比 = p_種類 == 泡の種類.ホモポリマー ? C_短いホモポリマーの深さの比 : C_置換の深さの比;
            return l_Is片鎖 || Get_割合(l_浅い深さ, l_深い深さ) < l_最小割合 || l_浅い深さ.A_合計 <= l_比 * l_深い深さ.A_合計 ? 泡の判定.誤り : 泡の判定.不明;
        }

        /// <summary>
        /// 浅い側の割合
        /// </summary>
        /// <param name="p_浅い">浅い側の深さ</param>
        /// <param name="p_深い">深い側の深さ</param>
        /// <returns>浅い / (深い + 浅い)</returns>
        public static double Get_割合(鎖ごとの深さ p_浅い, 鎖ごとの深さ p_深い)
        {
            return p_浅い.A_合計 / Math.Max(1D, p_浅い.A_合計 + p_深い.A_合計);
        }

        /// <summary>
        /// 2 本の道の違いが、ホモポリマーの長さの 1 塩基のずれだけか
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>長い側の連続の長さが C_ホモポリマーの最短 以上で、1 塩基の挿入か欠失だけで一致するなら真</returns>
        public static bool Isホモポリマーのずれ(string p_道1, string p_道2)
        {
            return Get_ホモポリマーの長さ(p_道1, p_道2) >= C_ホモポリマーの最短;
        }

        /// <summary>
        /// 2 本の道が 1 塩基の挿入か欠失だけで一致するとき、その塩基を含む長い側の連続の長さ
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>連続の長さ (1 塩基の挿入か欠失で一致しなければ 0)</returns>
        public static int Get_ホモポリマーの長さ(string p_道1, string p_道2)
        {
            var (l_長い, l_短い) = p_道1.Length >= p_道2.Length ? (p_道1, p_道2) : (p_道2, p_道1);
            if (l_長い.Length != l_短い.Length + 1)
            {
                return 0;
            }

            var l_位置 = 0;
            while (l_位置 < l_短い.Length && l_長い[l_位置] == l_短い[l_位置])
            {
                l_位置++;
            }

            if (!string.Equals(l_長い[(l_位置 + 1)..], l_短い[l_位置..], StringComparison.Ordinal))
            {
                return 0;
            }

            // 最初に食い違った位置の塩基を含む、長い側の連続の長さ (左へずらして消しても同じ配列になるので、左にも数える)
            var l_塩基 = l_長い[l_位置];
            var l_左 = l_位置;
            while (l_左 > 0 && l_長い[l_左 - 1] == l_塩基)
            {
                l_左--;
            }

            var l_右 = l_位置;
            while (l_右 + 1 < l_長い.Length && l_長い[l_右 + 1] == l_塩基)
            {
                l_右++;
            }

            return l_右 - l_左 + 1;
        }

        /// <summary>
        /// 同じ長さの 2 本の道の、食い違う塩基の数
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>食い違いの数 (長さが違えば -1)</returns>
        public static int Get_置換の数(string p_道1, string p_道2)
        {
            if (p_道1.Length != p_道2.Length)
            {
                return -1;
            }

            var l_数 = 0;
            for (var l_位置 = 0; l_位置 < p_道1.Length; l_位置++)
            {
                if (p_道1[l_位置] != p_道2[l_位置])
                {
                    l_数++;
                }
            }

            return l_数;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 2 本の道を深い順に並べる (同じ深さなら与えた順)
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <param name="p_深さ1">道の深さ</param>
        /// <param name="p_深さ2">もう 1 本の道の深さ</param>
        /// <returns>深い道、浅い道、それぞれの深さ</returns>
        private static (string A_深い, string A_浅い, 鎖ごとの深さ A_深い深さ, 鎖ごとの深さ A_浅い深さ) Get_深い順(string p_道1, string p_道2, 鎖ごとの深さ p_深さ1, 鎖ごとの深さ p_深さ2)
        {
            return p_深さ1.A_合計 >= p_深さ2.A_合計 ? (p_道1, p_道2, p_深さ1, p_深さ2) : (p_道2, p_道1, p_深さ2, p_深さ1);
        }

        /// <summary>
        /// 浅い側が、本物の違いとみるだけの深さと割合を持ち、両鎖に深い側と同じくらいの割合で出るか (片鎖の欠けは呼び出し側で見る)
        /// </summary>
        /// <param name="p_浅い">浅い側の深さ</param>
        /// <param name="p_深い">深い側の深さ</param>
        /// <param name="p_最小割合">割合の下限</param>
        /// <returns>本物の違いの根拠があれば真</returns>
        private static bool Is変異の根拠(鎖ごとの深さ p_浅い, 鎖ごとの深さ p_深い, double p_最小割合)
        {
            if (p_浅い.A_合計 < C_変異の最小深さ || Get_割合(p_浅い, p_深い) < p_最小割合)
            {
                return false;
            }

            // 鎖ごとの値が分からなければ (元のリードを渡さないとき)、割合と深さだけで決める
            if (Get_順鎖の割合(p_浅い) is not { } l_浅い割合 || Get_順鎖の割合(p_深い) is not { } l_深い割合)
            {
                return true;
            }

            return Math.Abs(l_浅い割合 - l_深い割合) <= C_鎖の割合の許容 + (1D / Math.Sqrt(p_浅い.A_合計));
        }

        /// <summary>
        /// 浅い側のどちらかの鎖が、深い側の鎖の割合から見込む深さより明らかに少ないか
        /// </summary>
        /// <param name="p_浅い">浅い側の深さ</param>
        /// <param name="p_深い">深い側の深さ</param>
        /// <returns>見込みの C_比で見る片鎖の比 倍未満か、C_比で見る片鎖の最小深さ 未満の鎖があれば真 (鎖ごとの値が分からなければ偽)</returns>
        private static bool Is比で片鎖に偏る(鎖ごとの深さ p_浅い, 鎖ごとの深さ p_深い)
        {
            if (p_浅い.A_順鎖 is not { } l_浅い順 || p_浅い.A_逆鎖 is not { } l_浅い逆 || p_深い.A_順鎖 is not { } l_深い順 || p_深い.A_逆鎖 is not { } l_深い逆 || l_深い順 + l_深い逆 <= 0D)
            {
                return false;
            }

            var l_見込み順 = p_浅い.A_合計 * l_深い順 / (l_深い順 + l_深い逆);
            var l_見込み逆 = p_浅い.A_合計 * l_深い逆 / (l_深い順 + l_深い逆);
            return l_浅い順 < C_比で見る片鎖の比 * l_見込み順 || l_浅い逆 < C_比で見る片鎖の比 * l_見込み逆 || l_浅い順 < C_比で見る片鎖の最小深さ || l_浅い逆 < C_比で見る片鎖の最小深さ;
        }

        /// <summary>
        /// 順鎖の割合 (順鎖 / 両鎖)
        /// </summary>
        /// <param name="p_深さ">深さ</param>
        /// <returns>割合 (鎖ごとの値が分からないか、どちらも 0 なら null)</returns>
        private static double? Get_順鎖の割合(鎖ごとの深さ p_深さ)
        {
            return p_深さ.A_順鎖 is { } l_順 && p_深さ.A_逆鎖 is { } l_逆 && l_順 + l_逆 > 0D ? l_順 / (l_順 + l_逆) : null;
        }

        /// <summary>
        /// 道の入口から出るもう 1 本の道と単純な泡を作るなら、その泡を返す
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_道1">入口から出る向きの道</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_長さの上限">道の長さの上限 (塩基)</param>
        /// <returns>泡の 2 本の道と違いの種類、なければ null</returns>
        private static (string A_道1, string A_道2, 泡の種類 A_種類)? Get_泡(Dictionary<string, List<string>> p_始まり, string p_道1, int p_k長, int p_長さの上限)
        {
            var l_入口 = p_道1[..(p_k長 - 1)];
            var l_出口 = p_道1[^(p_k長 - 1)..];
            if (string.Equals(l_入口, l_出口, StringComparison.Ordinal))
            {
                return null;
            }

            // 入口: 出 2 (この 2 本)、入 1
            var l_出る道 = p_始まり.GetValueOrDefault(l_入口, []);
            if (l_出る道.Count != 2 || TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_入口), p_k長).Count != 1)
            {
                return null;
            }

            var l_道2 = string.Equals(l_出る道[0], p_道1, StringComparison.Ordinal) ? l_出る道[1] : l_出る道[0];
            if (l_道2.Length > p_長さの上限 || string.Equals(l_道2, Util.V_逆相補(p_道1), StringComparison.Ordinal) || !l_道2.EndsWith(l_出口, StringComparison.Ordinal))
            {
                return null;
            }

            var (l_短い長さ, l_長い長さ) = (Math.Min(p_道1.Length, l_道2.Length), Math.Max(p_道1.Length, l_道2.Length));
            if (l_長い長さ > C_その他の泡の長さの倍率 * p_k長 && l_長い長さ > C_長い泡の長さの比の上限 * l_短い長さ)
            {
                return null;
            }

            // 出口: 入 2 (この 2 本)、出 1
            if (TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_出口), p_k長).Count != 2 || p_始まり.GetValueOrDefault(l_出口, []).Count != 1)
            {
                return null;
            }

            // 置換とホモポリマーの長さ違いは、今までどおり 2k+1 塩基以下の道だけ (それより長い泡は「その他」)
            var l_Is短い = p_道1.Length <= (2 * p_k長) + 1 && l_道2.Length <= (2 * p_k長) + 1;
            return l_Is短い && Isホモポリマーのずれ(p_道1, l_道2) ? (p_道1, l_道2, 泡の種類.ホモポリマー)
                : l_Is短い && Get_置換の数(p_道1, l_道2) == 1 ? (p_道1, l_道2, 泡の種類.置換)
                : (p_道1, l_道2, 泡の種類.その他);
        }

        #endregion
    }
}
