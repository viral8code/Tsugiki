using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 読み誤りが作る短い行き止まりの枝 (先端) を信頼できる k-mer 集合から取り除き、unitig を組み直す
    /// </summary>
    /// <remarks>
    /// リードの端に近い読み誤りは、正しい道から 1 塩基だけずれて、そのままリードの端で途切れる枝を作る。
    /// 枝は高々 k 個の k-mer (2k-1 塩基) で、深さは正しい道より低い。枝が残ると、正しい道が分岐点で切れる。
    /// 次の 3 つをすべて満たす枝だけを刈る。
    /// - 片方の端が行き止まりで、もう片方が分岐点につながり、長さが 2k-1 塩基以下
    /// - 深さ (中央値) が、分岐点の向こうで最も深い道の深さの C_深さの比 倍以下
    /// - 分岐点から先の塩基が、その道と C_許す食い違い数 か所以内しか違わない (同じ配列の誤った写しであること)
    /// 3 つ目で、アダプターや折り返しのような別の配列の枝は残る。
    /// k-mer を消すだけで辺は足さないので、別々の場所を繋ぐ誤結合は生まれない。
    /// </remarks>
    internal static class TipClipper
    {
        #region 型

        /// <summary>
        /// 分岐点から外へぶら下がる、誤りの枝だけでできた木
        /// </summary>
        /// <param name="A_節群">木の unitig (外へ向かう向き、根が先頭)</param>
        /// <param name="A_道の頭">分岐点の向こうで最も深い道の、先頭の 2k-1 塩基 (深さを比べる相手)</param>
        private sealed record 誤りの木(List<string> A_節群, string A_道の頭);

        #endregion

        #region 定数

        /// <summary>
        /// 刈る枝の深さの上限 (分岐点の向こうで最も深い道に対する比)
        /// </summary>
        public const double C_深さの比 = 0.5D;

        /// <summary>
        /// 分岐点から先が C_配列を問わない延び 以下の枝を刈る深さの上限 (分岐点の向こうで最も深い道に対する比)
        /// </summary>
        /// <remarks>
        /// GGC の後などで決まって起きる読み誤りは片方の鎖のリードにだけ出て、誤りの枝が本道の深さの半分を超え、
        /// 本道の分岐点の近くはその分だけ浅くなる。数塩基で行き止まる枝は別の配列としての意味を持たないので、本道より浅ければ刈る。
        /// </remarks>
        public const double C_短い延びの深さの比 = 0.8D;

        /// <summary>
        /// 刈る枝が、分岐点の向こうの道と違ってよい塩基の数
        /// </summary>
        public const int C_許す食い違い数 = 2;

        /// <summary>
        /// プライマーの塩基でできる枝とみなす、違いのある所の、枝の行き止まり側の端からの塩基数の上限 (プライマーの長さの目安)
        /// </summary>
        public const int C_プライマーの長さ = 35;

        /// <summary>
        /// 分岐点から先の長さがこれ以下の枝は、配列を問わずに刈る (数塩基では別の配列としての意味を持たない)
        /// </summary>
        public const int C_配列を問わない延び = 10;

        /// <summary>
        /// 刈って組み直す回数の上限 (枝の枝を順に刈る)
        /// </summary>
        public const int C_最大の回数 = 10;

        /// <summary>
        /// 継ぎ目を繋ぐ回数の上限 (タイル状のアンプリコンのデータだけ)
        /// </summary>
        public const int C_継ぎ目を繋ぐ回数の上限 = 100;

        /// <summary>
        /// まとめて刈る誤りの枝の木の、unitig の数の上限
        /// </summary>
        public const int C_木の節の上限 = 8;

        /// <summary>
        /// 折り返しの枝とみる、分岐点から先の長さの下限 (これより短い枝は配列を問わない刈り方で扱う)
        /// </summary>
        public const int C_折り返しの最短 = 12;

        /// <summary>
        /// 折り返しを見る短い配列の長さ
        /// </summary>
        public const int C_折り返しの窓 = 12;

        /// <summary>
        /// 分岐点から先の短い配列のうち、逆相補が分岐点のまわりに見つかる割合の下限
        /// </summary>
        public const double C_折り返しの割合 = 0.8D;

        /// <summary>
        /// 多数側を通しで 1 本にする泡の、少数側の割合の上限 (これを超える泡は切ったまま残す)
        /// </summary>
        public const double C_通す割合の上限 = 0.25D;

        /// <summary>
        /// 繋がった成分ごとに、多数側を通す泡の少数側の割合の合計の上限
        /// </summary>
        /// <remarks>
        /// 合計が 0.5 以下なら、どの泡でも多数側を持つゲノムが半分以上あるので、通しで書いた多数側の配列は、半分以上のゲノムに実在する 1 本になる (寄せ集めにならない)。
        /// </remarks>
        public const double C_通す割合の合計の上限 = 0.5D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 短い行き止まりの枝を刈りながら unitig を組み上げる
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合 (刈った k-mer はここから消える)</param>
        /// <returns>枝を刈った後の unitig 群 (序数順)</returns>
        public static List<string> Get_先端を刈ったunitig群(TrustedKmerIndex p_索引)
        {
            return Get_先端を刈ったunitig群(p_索引, new OriginalDepthMeter(p_索引, []), out _);
        }

        /// <summary>
        /// 短い行き止まりの枝を刈り、読み誤りとみられる泡を潰しながら unitig を組み上げる
        /// </summary>
        /// <remarks>
        /// 泡の入口や出口に枝が付いていると単純な泡に見えないので先に枝を刈り、
        /// 泡を潰して unitig が繋がると新しく刈れる枝が出てくるので、どちらも変わらなくなるまで繰り返す。
        /// </remarks>
        /// <param name="p_索引">信頼できる k-mer 集合 (刈った k-mer はここから消える)</param>
        /// <param name="p_深さ計">誤りの枝の木と泡の深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_潰した泡">潰した泡</param>
        /// <returns>枝を刈り泡を潰した後の unitig 群 (序数順)</returns>
        public static List<string> Get_先端を刈ったunitig群(TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, out List<潰した泡> p_潰した泡)
        {
            return Get_先端を刈ったunitig群(p_索引, p_深さ計, p_Is多数側を通す: true, out p_潰した泡, out _, out _);
        }

        /// <summary>
        /// 短い行き止まりの枝と折り返しの枝を刈り、読み誤りとみられる泡を潰し、本物の違いとみる泡は少数側を残しながら unitig を組み上げる
        /// </summary>
        /// <remarks>
        /// 読み誤りの枝と泡を変わらなくなるまで片付けてから、本物の違い (準種や少数派の変異) とみる泡を扱う。
        /// 多数側を通すときは、少数側の割合が C_通す割合の上限 以下で、繋がった成分ごとの割合の合計が C_通す割合の合計の上限 を超えない泡 (割合の小さい順) だけ、
        /// 少数側の k-mer を索引から外して多数側を通しで 1 本にする。外した少数側の道は p_変異 に残し、呼び出し側が別の配列として書き出す。
        /// それ以外の本物の違いの泡は切ったまま残す (p_変異 に通さない印で残し、呼び出し側が両方の枝に印を付ける)。
        /// </remarks>
        /// <param name="p_索引">信頼できる k-mer 集合 (刈った k-mer はここから消える)</param>
        /// <param name="p_深さ計">誤りの枝の木と泡の深さを測るもの (間引いたなら元のリードで数え直す)</param>
        /// <param name="p_Is多数側を通す">本物の違いの泡で、多数側を通しで 1 本にするか (偽ならすべて切ったまま残す)</param>
        /// <param name="p_潰した泡">読み誤りとみて潰した泡</param>
        /// <param name="p_変異">本物の違いとみて残した泡</param>
        /// <param name="p_折り返し">刈った折り返しの枝の、分岐点の向こうの道の頭 (どの配列に付いていたかを数えるため)</param>
        /// <param name="p_ライブラリ群">間引く前のリードのライブラリ (渡せば、切ったまま残すはずの泡を、連鎖で株ごとにまとめて通す。多数側を通すときだけ)</param>
        /// <param name="p_Is継ぎ目を繋ぐ">真なら、k-1 塩基より短く重なる行き止まりの端どうし (タイル状のアンプリコンの継ぎ目) を繋ぐ</param>
        /// <param name="p_埋めた道">渡せば、カットオフに届かない隙間を埋めた道をここに足す (どの配列に入ったかを数えるため)</param>
        /// <param name="p_渡りの枝">渡せば、先が別の所の写しだった枝の、分岐点の向こうの道の頭をここに足す (どの配列に付いていたかを数えるため)</param>
        /// <param name="p_浅い配列">渡せば、カットオフに届かない浅い所を別に組んで足し、足した配列をここに足す</param>
        /// <param name="p_数えられない泡">渡せば、枝ごとのリードを数えられずに切ったまま残した泡の枝 (正規向き) をここに足す (後で広いもつれと一緒に扱うため)</param>
        /// <returns>枝を刈り泡を片付けた後の unitig 群 (序数順)</returns>
        public static List<string> Get_先端を刈ったunitig群(TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, bool p_Is多数側を通す, out List<潰した泡> p_潰した泡, out List<変異の泡> p_変異, out List<string> p_折り返し, IReadOnlyList<(string A_順リード, string A_逆リード)>? p_ライブラリ群 = null, bool p_Is継ぎ目を繋ぐ = false, List<string>? p_埋めた道 = null, List<string>? p_渡りの枝 = null, List<string>? p_浅い配列 = null, HashSet<string>? p_数えられない泡 = null)
        {
            var l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            p_潰した泡 = [];
            p_折り返し = [];
            List<変異の泡> l_弱い変異 = [];
            var l_折り返しの数 = 0;
            var l_刈った数 = 0;
            var l_見送った数 = 0;
            var l_回数 = 0;
            var l_繋いだ回数 = 0;
            var l_プライマーの枝の数 = 0;
            for (var l_泡の回 = 0; l_泡の回 < C_最大の回数; l_泡の回++)
            {
                while (l_回数 < C_最大の回数)
                {
                    var (l_刈る枝, l_見送り) = Get_刈る枝(l_unitig群, p_索引, p_Is継ぎ目を繋ぐ, out var l_プライマーの枝);
                    l_プライマーの枝の数 += l_プライマーの枝;
                    l_見送った数 = l_見送り;
                    if (l_刈る枝.Count == 0)
                    {
                        break;
                    }

                    foreach (var l_枝 in l_刈る枝)
                    {
                        V_除去_枝(p_索引, l_枝);
                    }

                    l_刈った数 += l_刈る枝.Count;
                    l_回数++;
                    l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
                }

                // k-1 塩基より短い重なりで途切れた行き止まりの端どうし (タイル状のアンプリコンの継ぎ目) を繋ぎ、枝を刈り直す。
                // 繋ぐと次の継ぎ目が行き止まりになることがあるので、繋いだ回は泡の回に数えない (繋ぐ回は別に上限を置く)
                if (p_Is継ぎ目を繋ぐ && l_繋いだ回数 < C_継ぎ目を繋ぐ回数の上限 && GapJoiner.V_繋ぐ(p_索引, GapJoiner.Get_継ぎ目(l_unitig群, p_索引)) > 0)
                {
                    l_繋いだ回数++;
                    l_泡の回--;
                    l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
                    continue;
                }

                var l_木群 = Get_木の候補(l_unitig群, p_索引);
                var l_泡の候補 = BubblePopper.Get_泡の候補(l_unitig群, p_索引);
                var l_折り返し候補 = Get_折り返しの候補(l_unitig群, p_索引);
                if (l_木群.Count == 0 && l_泡の候補.Count == 0 && l_折り返し候補.Count == 0)
                {
                    break;
                }

                // 深さの比は、間引く前の元のリードで数え直してから決める (間引くと誤りの枝が本道に近い深さに見える)
                List<string> l_測る = [];
                foreach (var l_木 in l_木群)
                {
                    l_測る.Add(l_木.A_道の頭);
                    l_測る.AddRange(l_木.A_節群);
                }

                foreach (var (l_道1, l_道2, _) in l_泡の候補)
                {
                    l_測る.Add(l_道1);
                    l_測る.Add(l_道2);
                }

                foreach (var (l_枝, l_道の頭) in l_折り返し候補)
                {
                    l_測る.Add(l_枝);
                    l_測る.Add(l_道の頭);
                }

                var l_深さ群 = p_深さ計.Get_深さ群(l_測る);
                var l_読む位置 = 0;
                HashSet<string> l_消す = new(StringComparer.Ordinal);
                foreach (var l_木 in l_木群)
                {
                    var l_道の深さ = l_深さ群[l_読む位置];
                    var l_節の深さ = l_深さ群.Skip(l_読む位置 + 1).Take(l_木.A_節群.Count).ToList();
                    l_読む位置 += 1 + l_木.A_節群.Count;

                    // 浅いか、本道より浅くて片方の鎖のリードにほとんど出ない (決まった場所の読み誤り) なら刈る
                    var l_Is刈る = l_節の深さ.All(x => x.A_合計 <= C_深さの比 * l_道の深さ.A_合計 || (x.A_合計 < l_道の深さ.A_合計 && x.Is片鎖に偏る(l_道の深さ)));
                    if (l_Is刈る && l_木.A_節群.All(x => !l_消す.Contains(UnitigBuilder.Get_正規向き(x))))
                    {
                        foreach (var l_節 in l_木.A_節群)
                        {
                            _ = l_消す.Add(UnitigBuilder.Get_正規向き(l_節));
                        }

                        l_刈った数 += l_木.A_節群.Count;
                    }
                }

                var l_泡群 = new List<潰した泡>();
                var l_弱い変異群 = new List<変異の泡>();
                foreach (var (l_道1, l_道2, l_種類) in l_泡の候補)
                {
                    var (l_深さ1, l_深さ2) = (l_深さ群[l_読む位置], l_深さ群[l_読む位置 + 1]);
                    l_読む位置 += 2;
                    if (BubblePopper.Get_潰す泡(l_道1, l_道2, l_種類, l_深さ1, l_深さ2) is { } l_泡 && !l_消す.Contains(UnitigBuilder.Get_正規向き(l_泡.A_残した道)) && l_消す.Add(UnitigBuilder.Get_正規向き(l_泡.A_浅い道)))
                    {
                        // 割合が 1 割ほどより少ない違いは、両鎖に釣り合って出ても片鎖とみなされて潰れる。鎖の偏りを比で見て本物の違いなら、
                        // 今までどおり浅い側を消して多数側を通し (配列は変わらない)、少数側を別の配列として残す (多数側を通す書き方のときだけ)
                        if (p_Is多数側を通す && BubblePopper.Get_判定(l_道1, l_道2, l_種類, l_深さ1, l_深さ2, p_Is比で片鎖を見る: true) == 泡の判定.変異)
                        {
                            l_弱い変異群.Add(new 変異の泡(l_泡.A_残した道, l_泡.A_浅い道, l_泡.A_種類, l_泡.A_残した深さ, l_泡.A_消した深さ, A_Is通した: true));
                        }
                        else
                        {
                            l_泡群.Add(l_泡);
                            Logger.V_出力(メッセージID.泡を潰した, l_泡.A_種類, l_泡.A_残した道.Length, l_泡.A_浅い道.Length, l_泡.A_残した深さ, l_泡.A_消した深さ);
                        }
                    }
                }

                // 折り返しの枝 (近くの配列の逆向きの写しへ折り返して行き止まる、ライブラリを作るときの癖) は、本道の半分以下なら刈る。
                // 鎖の偏りは問わない (ヘアピン由来なら両鎖に出る)
                List<string> l_刈る折り返し = [];
                foreach (var (l_枝, l_道の頭) in l_折り返し候補)
                {
                    var (l_枝の深さ, l_道の深さ) = (l_深さ群[l_読む位置], l_深さ群[l_読む位置 + 1]);
                    l_読む位置 += 2;
                    if (l_枝の深さ.A_合計 <= C_深さの比 * l_道の深さ.A_合計 && l_消す.Add(UnitigBuilder.Get_正規向き(l_枝)))
                    {
                        l_刈る折り返し.Add(l_道の頭);
                        Logger.V_出力(メッセージID.折り返しを刈った, l_枝.Length - (p_索引.A_k長 - 1), l_枝の深さ.A_合計, l_道の深さ.A_合計);
                    }
                }

                if (l_消す.Count == 0)
                {
                    break;
                }

                p_折り返し.AddRange(l_刈る折り返し);
                l_折り返しの数 += l_刈る折り返し.Count;

                foreach (var l_配列 in l_消す)
                {
                    V_除去_枝(p_索引, l_配列);
                }

                p_潰した泡.AddRange(l_泡群);
                l_弱い変異.AddRange(l_弱い変異群);
                l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            // 少数派の株の k-mer が所々だけカットオフを越えてできた長い枝と小片は、本体を切ったり別の配列に見えたりするので控えへ移す (少数側は後で拾い直す)
            if (p_Is多数側を通す)
            {
                var (l_枝, l_小片) = (0, 0);
                using (new StageTimer("minor fragments"))
                {
                    (l_枝, l_小片) = MinorFragmentTrimmer.V_控えへ移す(l_unitig群, p_索引, p_深さ計);
                }

                if (l_枝 + l_小片 > 0)
                {
                    Logger.V_出力(メッセージID.少数派の断片を移した, l_枝, l_小片);
                    l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
                }

                // 残った行き止まりのうち、元のリードはあるのにカットオフに届かない所は、控えの k-mer で埋めて繋ぐ
                using (new StageTimer("fill gaps"))
                {
                    var l_埋める道 = GapFiller.Get_埋める道(l_unitig群, p_索引, p_深さ計, p_Is継ぎ目を繋ぐ);
                    if (l_埋める道.Count > 0)
                    {
                        GapFiller.V_埋める(p_索引, l_埋める道);
                        p_埋めた道?.AddRange(l_埋める道.Select(static x => x.A_道));
                        l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
                    }

                    var l_延ばした道 = p_Is継ぎ目を繋ぐ ? GapFiller.V_延ばして繋ぐ(l_unitig群, p_索引, p_深さ計) : [];
                    if (l_延ばした道.Count > 0)
                    {
                        p_埋めた道?.AddRange(l_延ばした道.Select(static x => x.A_道));
                        l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
                    }
                }

                // 残った行き止まりの枝のうち、先が別の所の写しのもの (サブゲノム RNA の継ぎ目や PCR のキメラ) は、外しても失う配列がないので刈る
                using (new StageTimer("junction tips"))
                {
                    var l_渡りの枝 = JunctionTipTrimmer.V_刈る(ref l_unitig群, p_索引, p_深さ計, p_Is継ぎ目を繋ぐ);
                    p_渡りの枝?.AddRange(l_渡りの枝);
                }

                // 両端とも本道に付く浅い渡りは行き止まりにならないので、分岐ごとに深さを比べて外す
                using (new StageTimer("weak links"))
                {
                    var l_外した数 = WeakLinkTrimmer.V_外す(ref l_unitig群, p_索引, p_深さ計);
                    if (l_外した数 > 0)
                    {
                        Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 分岐で隣の道の {WeakLinkTrimmer.C_浅い比:P0} 以下の深さしかない短い枝を {l_外した数} 本外した"));
                    }
                }

                // 浅い所はリードが足りていてもカットオフで落ちるので、控えの k-mer だけで別に組んで足す (アンプリコンは端で深さが急に変わるので使わない)
                if (!p_Is継ぎ目を繋ぐ && p_浅い配列 is not null)
                {
                    using (new StageTimer("shallow regions"))
                    {
                        p_浅い配列.AddRange(ShallowRegionAssembler.V_足す(ref l_unitig群, p_索引, p_深さ計, p_ライブラリ群));
                    }
                }
            }

            Logger.V_出力(メッセージID.先端を刈った, l_刈った数, l_回数, l_見送った数);
            if (l_プライマーの枝の数 > 0)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] そのうち {l_プライマーの枝の数} 本は、本道より深いが行き止まり側の端から {C_プライマーの長さ} 塩基以内だけが違う枝 (プライマーの塩基でできる枝) として刈った"));
            }
            if (l_折り返しの数 > 0)
            {
                Logger.V_出力(メッセージID.折り返しの数, l_折り返しの数);
            }

            p_変異 = Get_変異の泡(ref l_unitig群, p_索引, p_深さ計, p_Is多数側を通す);
            if (p_Is多数側を通す)
            {
                // 切ったまま残す泡のうち、入口と出口が 1 つずつの泡は、元のリードの連鎖で株ごとにまとめ、多い株の道を通す
                if (p_ライブラリ群 is { Count: > 0 })
                {
                    using (new StageTimer("phase bubbles"))
                    {
                        p_変異 = BubblePhaser.Get_相で通した変異(ref l_unitig群, p_索引, p_深さ計, p_変異, p_ライブラリ群, p_数えられない泡);
                    }
                }

                foreach (var l_泡 in l_弱い変異)
                {
                    Logger.V_出力(メッセージID.少数派を別に残した, l_泡.A_種類, l_泡.A_多数側の道.Length, l_泡.A_少数側の道.Length, l_泡.A_多数側の深さ, l_泡.A_少数側の深さ, l_泡.A_割合 * 100D);
                }

                // 割合の合計の上限 (C_通す割合の合計の上限) には数えない。今までは読み誤りとして消していた所に、少数側の配列を足すだけなので、配列も、ほかの泡の通す・切るも変わらない
                p_変異.AddRange(l_弱い変異);

                // カットオフ未満で落ちた少数側の道は、多数側を通した後の本道から組み立てて元のリードで確かめ、本物の違いとみたものだけ少数側として足す (同じく上限には数えない)
                // 刈った枝・潰した泡・通した少数側の k-mer も控えへ移っているので、もう少数側として残した違いと k-mer を共有するものは除く
                HashSet<string> l_残したkmer = new(StringComparer.Ordinal);
                foreach (var l_泡 in p_変異)
                {
                    for (var l_位置 = 0; l_位置 + p_索引.A_k長 <= l_泡.A_少数側の道.Length; l_位置++)
                    {
                        _ = l_残したkmer.Add(UnitigBuilder.Get_正規向き(l_泡.A_少数側の道.Substring(l_位置, p_索引.A_k長)));
                    }
                }

                using (new StageTimer("rescue minors"))
                {
                    p_変異.AddRange(MinorPathRescuer.Get_拾い直した変異(l_unitig群, p_索引, p_深さ計, l_残したkmer));
                }
            }
            return l_unitig群;
        }

        /// <summary>
        /// 本物の違いとみる泡を選び、多数側を通せるものは少数側の k-mer を索引から外して unitig を組み直す
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (組み直したらここが変わる)</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_深さ計">深さを測るもの</param>
        /// <param name="p_Is多数側を通す">多数側を通しで 1 本にするか</param>
        /// <returns>本物の違いとみた泡</returns>
        private static List<変異の泡> Get_変異の泡(ref List<string> p_unitig群, TrustedKmerIndex p_索引, OriginalDepthMeter p_深さ計, bool p_Is多数側を通す)
        {
            var l_候補 = BubblePopper.Get_通す泡の候補(p_unitig群, p_索引.A_k長);
            if (l_候補.Count == 0)
            {
                return [];
            }

            var l_深さ群 = p_深さ計.Get_深さ群([.. l_候補.SelectMany(static x => new[] { x.A_道1, x.A_道2, })]);
            List<変異の泡> l_変異群 = [];
            for (var l_番 = 0; l_番 < l_候補.Count; l_番++)
            {
                var (l_道1, l_道2, l_種類) = l_候補[l_番];
                var (l_深さ1, l_深さ2) = (l_深さ群[2 * l_番], l_深さ群[(2 * l_番) + 1]);
                if (BubblePopper.Get_判定(l_道1, l_道2, l_種類, l_深さ1, l_深さ2) != 泡の判定.変異)
                {
                    continue;
                }

                l_変異群.Add(l_深さ1.A_合計 >= l_深さ2.A_合計 ? new 変異の泡(l_道1, l_道2, l_種類, l_深さ1.A_合計, l_深さ2.A_合計, A_Is通した: false) : new 変異の泡(l_道2, l_道1, l_種類, l_深さ2.A_合計, l_深さ1.A_合計, A_Is通した: false));
            }

            if (p_Is多数側を通す && l_変異群.Count > 0)
            {
                // 繋がった成分ごとに、割合の小さい泡から合計が上限を超えない所まで通す
                var l_成分 = Get_成分番号(p_unitig群, p_索引.A_k長);
                foreach (var l_組 in l_変異群.Select((x, i) => (A_泡: x, A_番: i)).GroupBy(x => l_成分[UnitigBuilder.Get_正規向き(x.A_泡.A_多数側の道)]))
                {
                    var l_合計 = 0D;
                    foreach (var (l_泡, l_番) in l_組.OrderBy(static x => x.A_泡.A_割合).ThenBy(static x => UnitigBuilder.Get_正規向き(x.A_泡.A_多数側の道), StringComparer.Ordinal))
                    {
                        if (l_泡.A_割合 <= C_通す割合の上限 && l_合計 + l_泡.A_割合 <= C_通す割合の合計の上限)
                        {
                            l_合計 += l_泡.A_割合;
                            l_変異群[l_番] = l_泡 with { A_Is通した = true };
                        }
                    }
                }
            }

            foreach (var l_泡 in l_変異群)
            {
                Logger.V_出力(l_泡.A_Is通した ? メッセージID.少数派を別に残した : メッセージID.変異の泡を切った, l_泡.A_種類, l_泡.A_多数側の道.Length, l_泡.A_少数側の道.Length, l_泡.A_多数側の深さ, l_泡.A_少数側の深さ, l_泡.A_割合 * 100D);
                if (l_泡.A_Is通した)
                {
                    V_除去_枝(p_索引, l_泡.A_少数側の道);
                }
            }

            if (l_変異群.Any(static x => x.A_Is通した))
            {
                p_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            return l_変異群;
        }

        /// <summary>
        /// unitig ごとの、k-1 塩基の重なりで繋がる成分の番号
        /// </summary>
        /// <param name="p_unitig群">unitig 群 (正規向き)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>正規向きの unitig → 成分の番号 (成分で最も若い unitig の番号)</returns>
        internal static Dictionary<string, int> Get_成分番号(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_始まり = Get_始まりの表(p_unitig群, p_k長);
            var l_番号 = new Dictionary<string, int>(StringComparer.Ordinal);
            for (var l_位置 = 0; l_位置 < p_unitig群.Count; l_位置++)
            {
                l_番号.TryAdd(UnitigBuilder.Get_正規向き(p_unitig群[l_位置]), l_位置);
            }

            var l_親 = Enumerable.Range(0, p_unitig群.Count).ToArray();
            int Get_根(int p_位置)
            {
                while (l_親[p_位置] != p_位置)
                {
                    l_親[p_位置] = l_親[l_親[p_位置]];
                    p_位置 = l_親[p_位置];
                }

                return p_位置;
            }

            for (var l_位置 = 0; l_位置 < p_unitig群.Count; l_位置++)
            {
                foreach (var l_向き in new[] { p_unitig群[l_位置], Util.V_逆相補(p_unitig群[l_位置]), })
                {
                    foreach (var l_次 in Get_続き(l_始まり, l_向き, p_k長))
                    {
                        var (l_根1, l_根2) = (Get_根(l_位置), Get_根(l_番号[UnitigBuilder.Get_正規向き(l_次)]));
                        if (l_根1 != l_根2)
                        {
                            l_親[Math.Max(l_根1, l_根2)] = Math.Min(l_根1, l_根2);
                        }
                    }
                }
            }

            return l_番号.ToDictionary(static x => x.Key, x => Get_根(x.Value), StringComparer.Ordinal);
        }

        /// <summary>
        /// 折り返しの枝の候補を集める (索引は変えない、深さはまだ見ない)
        /// </summary>
        /// <remarks>
        /// ライブラリを作るときに、断片がヘアピンのように折り返して近くの配列の逆向きの写しに繋がることがある。
        /// その継ぎ目の k-mer は、本道から外れて少し延び、行き止まる枝になる (挿入が短いと、逆向きの本道まで届かない)。
        /// 次をすべて満たす枝を候補にする。
        /// - 片方の端が行き止まりで、もう片方が分岐点につながり、長さが 2k-1 塩基以下 (環に閉じない)
        /// - 分岐点から先が C_折り返しの最短 塩基以上 (それより短い枝は配列を問わない刈り方で扱う)
        /// - 分岐点の向こうで最も深い道が、枝より先まで続く (ゲノムの端の折り返しは残す)
        /// - 分岐点から先の C_折り返しの窓 塩基の配列のうち C_折り返しの割合 以上で、逆相補が分岐点の手前 k-1 塩基と向こうの道の k 塩基の中に見つかる
        /// 深さ (元のリード) は呼び出し側で比べる。
        /// </remarks>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>枝 (分岐点から外へ向かう向き) と、分岐点の向こうで最も深い道の頭 (2k-1 塩基まで)</returns>
        internal static List<(string A_枝, string A_道の頭)> Get_折り返しの候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_上限長 = (2 * l_k長) - 1;
            var l_始まり = Get_始まりの表(p_unitig群, l_k長);
            List<(string A_枝, string A_道の頭)> l_候補 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > l_上限長 || l_unitig.Length - (l_k長 - 1) < C_折り返しの最短 || CircularGenomeResolver.Is環に閉じる(l_unitig, l_k長))
                {
                    continue;
                }

                foreach (var l_枝 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (Get_続き(l_始まり, l_枝, l_k長).Count != 0 || Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長).Count == 0)
                    {
                        continue;
                    }

                    var l_道 = Get_最も深い道(l_始まり, l_枝, p_索引);
                    if (l_道 is null || !Is先まで続く(l_始まり, l_道, l_枝.Length + 1, l_k長))
                    {
                        break;
                    }

                    var l_道の頭 = Get_延ばした道(l_始まり, l_道, l_上限長, l_k長);
                    l_道の頭 = l_道の頭[..Math.Min(l_道の頭.Length, l_上限長)];
                    if (Get_折り返しの割合(l_枝[(l_k長 - 1)..], l_枝[..(l_k長 - 1)] + l_道の頭[(l_k長 - 1)..]) >= C_折り返しの割合)
                    {
                        l_候補.Add((l_枝, l_道の頭));
                    }

                    break;
                }
            }

            return l_候補;
        }

        /// <summary>
        /// 枝の分岐点から先の配列のうち、逆相補が分岐点のまわりの配列に見つかる短い配列の割合
        /// </summary>
        /// <param name="p_先">分岐点から先の配列</param>
        /// <param name="p_まわり">分岐点の手前と向こうの配列</param>
        /// <returns>C_折り返しの窓 塩基の配列のうち、逆相補がまわりにあるものの割合 (先が窓より短ければ 0)</returns>
        public static double Get_折り返しの割合(string p_先, string p_まわり)
        {
            var l_窓の数 = p_先.Length - C_折り返しの窓 + 1;
            if (l_窓の数 <= 0)
            {
                return 0D;
            }

            var l_逆のまわり = Util.V_逆相補(p_まわり);
            var l_見つかった = 0;
            for (var l_位置 = 0; l_位置 < l_窓の数; l_位置++)
            {
                if (l_逆のまわり.AsSpan().Contains(p_先.AsSpan(l_位置, C_折り返しの窓), StringComparison.Ordinal))
                {
                    l_見つかった++;
                }
            }

            return (double)l_見つかった / l_窓の数;
        }

        /// <summary>
        /// 刈る枝を選ぶ (索引は変えない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>刈る枝 (分岐点から外へ向かう向き) と、形と深さは合うが配列が道と合わず残した枝の数</returns>
        public static (List<string> A_刈る枝, int A_見送った数) Get_刈る枝(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            return Get_刈る枝(p_unitig群, p_索引, p_Isプライマーの枝も刈る: false, out _);
        }

        /// <summary>
        /// 刈る枝を選ぶ (タイル状のアンプリコンでは、プライマーの塩基でできる枝も深さによらず選ぶ)
        /// </summary>
        /// <remarks>
        /// アンプリコンのリードはプライマーから始まるので、プライマーの塩基が試料のゲノムと違う所では、隣のアンプリコンのリードが
        /// プライマーの塩基を持って始まり、違いの先で本道に合流する短い行き止まりの枝になる。本道のその所は手前のアンプリコンのリードだけで覆われ、
        /// 枝のほうが深いこともあるので、深さの比では刈れない。そこで p_Isプライマーの枝も刈る なら、深さの比を満たさない枝でも、
        /// 本道との違いが C_許す食い違い数 以下で、違いがすべて枝の行き止まり側の端から C_プライマーの長さ 塩基以内にあり、本道が枝より先まで続くなら刈る
        /// (本道の配列は手前のアンプリコンが読んだ試料の配列)。
        /// </remarks>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_Isプライマーの枝も刈る">真なら、プライマーの塩基でできる枝も深さによらず刈る</param>
        /// <param name="p_プライマーの枝の数">そのうち、深さの比を満たさずプライマーの違いとみて選んだ枝の数</param>
        /// <returns>刈る枝と、配列が本道と違うため見送った枝の数</returns>
        public static (List<string> A_刈る枝, int A_見送った数) Get_刈る枝(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引, bool p_Isプライマーの枝も刈る, out int p_プライマーの枝の数)
        {
            p_プライマーの枝の数 = 0;
            var l_k長 = p_索引.A_k長;
            var l_始まり = Get_始まりの表(p_unitig群, l_k長);
            HashSet<string> l_刈る枝 = new(StringComparer.Ordinal);
            var l_見送った数 = 0;
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > (2 * l_k長) - 1 || CircularGenomeResolver.Is環に閉じる(l_unitig, l_k長))
                {
                    continue;
                }

                foreach (var l_枝 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    var l_Is行き止まり = Get_続き(l_始まり, l_枝, l_k長).Count == 0;
                    var l_Isつながる = Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長).Count > 0;
                    if (!l_Is行き止まり || !l_Isつながる)
                    {
                        continue;
                    }

                    var l_道 = Get_最も深い道(l_始まり, l_枝, p_索引);
                    var l_延び = l_枝.Length - (l_k長 - 1);
                    var l_比 = l_延び <= C_配列を問わない延び ? C_短い延びの深さの比 : C_深さの比;
                    if (l_道 is null)
                    {
                        break;
                    }

                    if (Get_深さ(p_索引, l_枝, l_枝.Length) > l_比 * Get_深さ(p_索引, l_道, (2 * l_k長) - 1))
                    {
                        if (p_Isプライマーの枝も刈る && Isプライマーの違い(l_枝, Get_延ばした道(l_始まり, l_道, l_枝.Length, l_k長), l_k長))
                        {
                            _ = l_刈る枝.Add(l_枝);
                            p_プライマーの枝の数++;
                        }

                        break;
                    }

                    var l_延ばした道 = Get_延ばした道(l_始まり, l_道, l_枝.Length, l_k長);
                    if (l_延び <= C_配列を問わない延び || (l_延ばした道.Length >= l_枝.Length && Get_食い違い数(l_枝, l_延ばした道, l_k長) <= C_許す食い違い数))
                    {
                        _ = l_刈る枝.Add(l_枝);
                    }
                    else
                    {
                        l_見送った数++;
                    }

                    break;
                }
            }

            return ([.. l_刈る枝.Order(StringComparer.Ordinal)], l_見送った数);
        }

        /// <summary>
        /// k-mer から外へ向かって辿り、分岐も合流もなく k 個の k-mer 以内で行き止まるか (環の継ぎ目に付いた誤りの枝か)
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_最初のkmer">枝の最初の k-mer (外へ向かう向き)</param>
        /// <returns>短い行き止まりなら真</returns>
        public static bool Is短い行き止まり(TrustedKmerIndex p_索引, byte[] p_最初のkmer)
        {
            var l_k長 = p_索引.A_k長;
            var l_現在 = (byte[])p_最初のkmer.Clone();
            var l_候補 = new byte[l_k長];
            for (var l_個数 = 1; ; l_個数++)
            {
                byte[]? l_次 = null;
                var l_次の数 = 0;
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    l_現在.AsSpan(1).CopyTo(l_候補);
                    l_候補[^1] = l_塩基;
                    if (p_索引.Haskmer(l_候補))
                    {
                        l_次の数++;
                        l_次 = (byte[])l_候補.Clone();
                    }
                }

                if (l_次の数 == 0)
                {
                    return true;
                }

                if (l_次の数 > 1 || l_個数 >= l_k長 || p_索引.Get_入次数(l_次!) != 1)
                {
                    return false;
                }

                l_現在 = l_次!;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 誤りの枝の木の候補を集める (索引は変えない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>形の合う木 (深さはまだ見ていない)</returns>
        private static List<誤りの木> Get_木の候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_始まり = Get_始まりの表(p_unitig群, l_k長);
            List<誤りの木> l_木群 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > (2 * l_k長) - 1 || CircularGenomeResolver.Is環に閉じる(l_unitig, l_k長))
                {
                    continue;
                }

                foreach (var l_根 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (Get_続き(l_始まり, l_根, l_k長).Count > 0 && Get_続き(l_始まり, Util.V_逆相補(l_根), l_k長).Count > 0 && Get_刈る木(l_始まり, l_根, p_索引) is { } l_木)
                    {
                        l_木群.Add(l_木);
                        break;
                    }
                }
            }

            return l_木群;
        }

        /// <summary>
        /// 分岐点から外へ向かう unitig の先が、誤りの枝だけでできた木 (枝の枝) の形なら、その木を返す (深さの比は呼び出し側で確かめる)
        /// </summary>
        /// <remarks>
        /// 同じ場所の近くで読み誤りが重なると、行き止まりの枝が 2 本以上合流してから本道に入る。
        /// 合流した先の unitig は行き止まりではないので 1 本ずつ刈る方法では刈れず、合流前の枝どうしで深さを比べてしまう。
        /// 次をすべて満たすときだけ、木をまとめて刈る。
        /// - 再合流がなく (どの節も親以外から入られず、同じ unitig が向きを変えて二度出ない)、葉がすべて行き止まり
        /// - 分岐点から最も遠い葉まで 2k-1 塩基以下、節の数は C_木の節の上限 以下
        /// - 木のどの節も、分岐点の向こうで最も深い道の C_深さの比 倍以下か、その道より浅く片方の鎖のリードにほとんど出ない
        ///   (元のリードで測るため、呼び出し側で確かめる)
        /// - その道が、最も長い葉より先まで続く (ゲノムの本当の端や被覆の途切れでは刈らない)
        /// - どの葉も、その道と C_許す食い違い数 か所以内しか違わない (延びが C_配列を問わない延び 以下の葉は問わない)
        /// </remarks>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_根">分岐点から外へ向かう unitig (行き止まりでないもの)</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>木の候補、形が合わなければ null</returns>
        private static 誤りの木? Get_刈る木(Dictionary<string, List<string>> p_始まり, string p_根, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_上限長 = (2 * l_k長) - 1;
            if (p_根.Length > l_上限長)
            {
                return null;
            }

            var l_道 = Get_最も深い道(p_始まり, p_根, p_索引);
            if (l_道 is null)
            {
                return null;
            }

            List<string> l_節群 = [];
            List<string> l_葉群 = [];
            HashSet<string> l_見た = new(StringComparer.Ordinal);
            var l_積み = new Stack<(string A_節, string A_ここまで)>();
            l_積み.Push((p_根, p_根));
            while (l_積み.Count > 0)
            {
                var (l_節, l_ここまで) = l_積み.Pop();
                if (l_ここまで.Length > l_上限長 || l_節群.Count >= C_木の節の上限 || !l_見た.Add(UnitigBuilder.Get_正規向き(l_節)))
                {
                    return null;
                }

                // 根以外は親からしか入られない (別の所から入られるなら再合流で、木ではない)
                if (l_節群.Count > 0 && Get_続き(p_始まり, Util.V_逆相補(l_節), l_k長).Count != 1)
                {
                    return null;
                }

                l_節群.Add(l_節);
                var l_続き = Get_続き(p_始まり, l_節, l_k長);
                if (l_続き.Count == 0)
                {
                    l_葉群.Add(l_ここまで);
                    continue;
                }

                foreach (var l_子 in l_続き)
                {
                    l_積み.Push((l_子, l_ここまで + l_子[(l_k長 - 1)..]));
                }
            }

            if (l_見た.Contains(UnitigBuilder.Get_正規向き(l_道)))
            {
                return null;
            }

            var l_最も長い葉 = l_葉群.Max(x => x.Length);
            if (!Is先まで続く(p_始まり, l_道, l_最も長い葉 + 1, l_k長))
            {
                return null;
            }

            foreach (var l_葉 in l_葉群)
            {
                if (l_葉.Length - (l_k長 - 1) <= C_配列を問わない延び)
                {
                    continue;
                }

                var l_延ばした道 = Get_延ばした道(p_始まり, l_道, l_葉.Length, l_k長);
                if (l_延ばした道.Length < l_葉.Length || Get_食い違い数(l_葉, l_延ばした道, l_k長) > C_許す食い違い数)
                {
                    return null;
                }
            }

            return new 誤りの木(l_節群, l_道[..Math.Min(l_道.Length, l_上限長)]);
        }

        /// <summary>
        /// 道が、指定の長さより先まで続くか (分岐に出会えば続くとみなす)
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_道">分岐点から出る道</param>
        /// <param name="p_長さ">続いてほしい長さ</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>その長さまで行き止まらずに続くなら真</returns>
        internal static bool Is先まで続く(Dictionary<string, List<string>> p_始まり, string p_道, int p_長さ, int p_k長)
        {
            var l_長さ = p_道.Length;
            var l_末尾 = p_道;
            for (var l_回 = 0; l_長さ < p_長さ && l_回 < p_長さ; l_回++)
            {
                var l_続き = Get_続き(p_始まり, l_末尾, p_k長);
                if (l_続き.Count != 1)
                {
                    return l_続き.Count > 1;
                }

                l_末尾 = l_続き[0];
                l_長さ += l_末尾.Length - (p_k長 - 1);
            }

            return l_長さ >= p_長さ;
        }

        /// <summary>
        /// 始まりの k-1 塩基から、その塩基で始まる向きの unitig を引く表を作る
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>始まりの k-1 塩基 → その向きの unitig</returns>
        internal static Dictionary<string, List<string>> Get_始まりの表(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_表 = new Dictionary<string, List<string>>(StringComparer.Ordinal);
            foreach (var l_unitig in p_unitig群)
            {
                foreach (var l_向き in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    var l_鍵 = l_向き[..(p_k長 - 1)];
                    if (!l_表.TryGetValue(l_鍵, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_表[l_鍵] = l_一覧;
                    }

                    if (!l_一覧.Contains(l_向き))
                    {
                        l_一覧.Add(l_向き);
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 向きのついた unitig の末尾から続く unitig
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_配列">向きのついた unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>続く unitig (その向き)</returns>
        internal static List<string> Get_続き(Dictionary<string, List<string>> p_始まり, string p_配列, int p_k長)
        {
            return p_始まり.TryGetValue(p_配列[^(p_k長 - 1)..], out var l_一覧) ? l_一覧 : [];
        }

        /// <summary>
        /// 枝と同じ分岐点から出る、枝以外で最も深い道
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_枝">分岐点から外へ向かう枝</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>最も深い道、なければ null</returns>
        internal static string? Get_最も深い道(Dictionary<string, List<string>> p_始まり, string p_枝, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            string? l_最良 = null;
            var l_最良の深さ = -1D;
            foreach (var l_道 in p_始まり.GetValueOrDefault(p_枝[..(l_k長 - 1)], []))
            {
                if (string.Equals(l_道, p_枝, StringComparison.Ordinal))
                {
                    continue;
                }

                var l_深さ = Get_深さ(p_索引, l_道, (2 * l_k長) - 1);
                if (l_深さ > l_最良の深さ)
                {
                    l_最良 = l_道;
                    l_最良の深さ = l_深さ;
                }
            }

            return l_最良;
        }

        /// <summary>
        /// 道を、分岐のない続きを足して枝の長さまで延ばす
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_道">分岐点から出る道</param>
        /// <param name="p_長さ">延ばしたい長さ</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>延ばした道 (続きが分かれるか尽きれば、そこまで)</returns>
        internal static string Get_延ばした道(Dictionary<string, List<string>> p_始まり, string p_道, int p_長さ, int p_k長)
        {
            var l_道 = p_道;
            for (var l_回 = 0; l_道.Length < p_長さ && l_回 < p_長さ; l_回++)
            {
                var l_続き = Get_続き(p_始まり, l_道, p_k長);
                if (l_続き.Count != 1)
                {
                    break;
                }

                l_道 += l_続き[0][(p_k長 - 1)..];
            }

            return l_道;
        }

        /// <summary>
        /// 枝と本道の違いが、プライマーの塩基でできる違いか (分岐点から先の違いが 1 から C_許す食い違い数 個で、どれも枝の行き止まり側の端から C_プライマーの長さ 塩基以内)
        /// </summary>
        /// <param name="p_枝">枝 (分岐点の k-1 塩基を頭に含み、末尾が行き止まり)</param>
        /// <param name="p_道">分岐点から延ばした本道 (枝より短ければ偽)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>プライマーの違いとみなせば真</returns>
        public static bool Isプライマーの違い(string p_枝, string p_道, int p_k長)
        {
            if (p_道.Length < p_枝.Length)
            {
                return false;
            }

            var l_違い = Enumerable.Range(p_k長 - 1, p_枝.Length - (p_k長 - 1)).Where(x => p_枝[x] != p_道[x]).ToList();
            return l_違い.Count is > 0 and <= C_許す食い違い数 && l_違い.All(x => x >= p_枝.Length - C_プライマーの長さ);
        }

        /// <summary>
        /// 分岐点から先 (先頭の k-1 塩基より後) の、短いほうの長さでの食い違いの数
        /// </summary>
        /// <param name="p_枝">枝</param>
        /// <param name="p_道">道</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>食い違いの数</returns>
        public static int Get_食い違い数(string p_枝, string p_道, int p_k長)
        {
            var l_長さ = Math.Min(p_枝.Length, p_道.Length);
            var l_数 = 0;
            for (var l_位置 = p_k長 - 1; l_位置 < l_長さ; l_位置++)
            {
                if (p_枝[l_位置] != p_道[l_位置])
                {
                    l_数++;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 配列の先頭から指定の長さまでにある k-mer の出現回数の中央値
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ">見る長さ (配列より長ければ配列全体)</param>
        /// <returns>中央値</returns>
        internal static double Get_深さ(TrustedKmerIndex p_索引, string p_配列, int p_長さ)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_配列[..Math.Min(p_長さ, p_配列.Length)]);
            var l_回数 = new List<ulong>();
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                l_回数.Add(p_索引.Get_カバレッジ(l_塩基列.AsSpan(l_位置, l_k長)));
            }

            if (l_回数.Count == 0)
            {
                return 0D;
            }

            l_回数.Sort();
            return l_回数[l_回数.Count / 2];
        }

        /// <summary>
        /// 枝の k-mer をすべて信頼できる k-mer 集合から消す
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_枝">枝</param>
        internal static void V_除去_枝(TrustedKmerIndex p_索引, string p_枝)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_枝);
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                p_索引.V_除去(l_塩基列.AsSpan(l_位置, l_k長));
            }
        }

        #endregion
    }
}
