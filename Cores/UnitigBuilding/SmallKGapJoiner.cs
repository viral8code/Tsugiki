using System.Collections.Concurrent;
using System.Runtime.InteropServices;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 浅くて組み上げの k では道が切れる行き止まりの間を、k を下げて辿って繋ぐ
    /// </summary>
    /// <remarks>
    /// リードが数本しかない所では、長い k-mer は回数の下限に届かず、GapFiller でも辿れない。回数の下限を下げると、読み誤りのある 1〜2 本のリードで塩基を決めることになる。
    /// k を下げれば、同じリードから取れる k-mer が増え、下限を変えずに届く。全体の k を下げると反復で切れるので、行き止まりの近くに乗るリードだけで辿る。
    /// 小さい k では、縦の繰り返しが縮んだ道がただ 1 本に見えることがある。そこで大きい k から順に試し、初めて道が見つかった k で 1 本に決まらなければ、それより小さい k は試さない。
    /// 端の近くの目印だけでは、間の真ん中だけに乗るリードが漏れる。そこで、端から辿れた k-mer を目印に足して、リードを集め直してから道を探す。
    /// それでも間が長いほうの道だけが漏れて、短い道がただ 1 本に見えることがある。繋ぐ所が見つかったら、もう一度目印を足して集め直し、同じ繋ぎになるものだけを採る。
    /// 数える量は、結果を変えずに減らす。k-mer が n 回出れば、その中の 25-mer も n 回以上出るので、25-mer で辿ってどこにも着かない端は、大きい k でも着かない。
    /// 大きい k の k-mer も、25-mer で届く範囲にあるものだけを数えればよい。
    /// </remarks>
    internal static class SmallKGapJoiner
    {
        #region 定数

        /// <summary>
        /// 組み上げの k の後に試す k (大きい順)
        /// </summary>
        public static readonly int[] C_試すk群 = [45, 31, 25];

        /// <summary>
        /// リードを集める目印の長さ
        /// </summary>
        public const int C_目印の長さ = LeftoverAssembler.C_k長;

        /// <summary>
        /// 目印を置く、端からの距離の上限 (塩基)
        /// </summary>
        public const int C_端からの上限 = 1_000;

        /// <summary>
        /// リードの中で目印を探す間隔 (塩基)
        /// </summary>
        public const int C_目印を探す間隔 = 8;

        /// <summary>
        /// 道の k-mer が、集めたリードに出る回数の下限
        /// </summary>
        public const int C_回数の下限 = 3;

        /// <summary>
        /// 別の道とみる k-mer の回数の下限
        /// </summary>
        public const int C_別の道の回数の下限 = 2;

        /// <summary>
        /// 辿る長さの上限 (塩基)
        /// </summary>
        public const int C_長さの上限 = 1_000;

        /// <summary>
        /// 1 つの端から辿る k-mer の数の上限 (超えたら反復とみて諦める)
        /// </summary>
        public const int C_辿る数の上限 = 5_000;

        /// <summary>
        /// 届く範囲を探すときに、いちばん大きい k の並びで見る数の上限 (超えたら 25-mer だけで広めに探す)
        /// </summary>
        public const int C_並びで探す数の上限 = 300_000;

        /// <summary>
        /// 届く範囲を探すときに、分けて同時に調べる層の大きさの下限
        /// </summary>
        private const int C_分けて調べる層の大きさ = 1_024;

        /// <summary>
        /// 先に読んでおくリードの束の大きさ
        /// </summary>
        private const int C_先に読む束の大きさ = 1_024;

        /// <summary>
        /// 先に読んでおく束の数
        /// </summary>
        private const int C_先に読む束の数 = 8;

        /// <summary>
        /// 集めるリードの数の上限 (超えたら、この段を見送る)
        /// </summary>
        public const int C_集めるリードの上限 = 2_000_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 入力のリードの対を順に返す。使えない品質の塩基がないと分かっていれば、塩基列の控えから品質なし (空文字) で返す
        /// </summary>
        /// <param name="p_引数">引数</param>
        /// <returns>リードの対</returns>
        public static IEnumerable<リードの対> Get_対群(Parameters p_引数)
        {
            List<(IEnumerable<string> A_順, IEnumerable<string> A_逆)> l_控え群 = [];
            for (var l_番 = 0; l_番 < p_引数.A_ライブラリ数; l_番++)
            {
                var (l_順パス, l_逆パス) = p_引数.A_ライブラリ群[l_番];
                var l_品質の下限 = p_引数.Get_Phredオフセット(l_番) + p_引数.A_クオリティカットオフ;
                if (塩基列控え.Get_品質の下限を満たす控えの塩基列(l_順パス, l_品質の下限) is not { } l_順 || (string.IsNullOrWhiteSpace(l_逆パス) ? [] : 塩基列控え.Get_品質の下限を満たす控えの塩基列(l_逆パス, l_品質の下限)) is not { } l_逆)
                {
                    return LeftoverAssembler.Get_対群(p_引数);
                }

                l_控え群.Add((l_順, l_逆));
            }

            return l_控え群.SelectMany(static x => Get_組(x.A_順, x.A_逆));

            static IEnumerable<リードの対> Get_組(IEnumerable<string> p_順, IEnumerable<string> p_逆)
            {
                using var l_逆の列 = Get_先読み(p_逆).GetEnumerator();
                foreach (var l_リード in p_順)
                {
                    yield return new リードの対(l_リード, string.Empty, l_逆の列.MoveNext() ? l_逆の列.Current : string.Empty, string.Empty, 0);
                }
            }
        }

        /// <summary>
        /// 行き止まりの間を、近くのリードの k-mer で、k を下げながら辿って繋ぐ
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">組み上げの k 長</param>
        /// <param name="p_対群">リードの対 (単独のリードは相方を空にする)</param>
        /// <param name="p_深さを測る">配列ごとの、k-mer の深さの中央値を測る手段</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <param name="p_繋いだ所">繋いだ所の配列 (両側の k 塩基ずつを含む)</param>
        /// <returns>繋いだ後の unitig 群 (序数順)。繋ぐ所がなければ元のまま</returns>
        public static List<string> Get_繋いだunitig群(List<string> p_unitig群, int p_k長, IEnumerable<リードの対> p_対群, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, int p_スレッド数, out List<string> p_繋いだ所)
        {
            p_繋いだ所 = [];
            var l_長い群 = p_unitig群.Where(x => x.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長 && !CircularGenomeResolver.Is環に閉じる(x, p_k長)).ToList();
            var l_端群 = l_長い群.SelectMany(static x => new[] { x, Util.V_逆相補(x), }).ToList();
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, p_k長);
            var l_残る端 = Enumerable.Range(0, l_端群.Count).Where(x => TipClipper.Get_続き(l_始まり, l_端群[x], p_k長).Count == 0).ToHashSet();
            if (l_残る端.Select(static x => x >> 1).Distinct().Count() < 2)
            {
                return p_unitig群;
            }

            int[] l_k群 = [.. C_試すk群.Where(x => x < p_k長).Prepend(p_k長).Where(static x => x is > 31 and < 64), .. C_試すk群.Where(x => x <= 31 && x != p_k長)];
            var l_リード = new 近くのリード(Get_端の目印(p_unitig群, [.. l_残る端.Select(x => l_端群[x])]), l_端群, l_k群[0], p_対群, p_スレッド数);
            if (!l_リード.V_集める() || !(l_リード.V_足す_目印(l_端群, l_残る端, l_残る端, 2 * p_k長) ? l_リード.V_集める() : true))
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 行き止まりの端の近くのリードが {C_集めるリードの上限:N0} 本を超えたので、間を辿る段は見送る"));
                return p_unitig群;
            }

            // 25-mer でどこにも着かない端は、大きい k でも着かない
            var l_25の辿り = l_リード.Get_目印の長さの辿り(l_端群, l_残る端, 2 * p_k長);
            var l_動く端 = Get_端ごと([.. l_残る端], p_スレッド数, x => l_25の辿り.Get_着く端(x, C_回数の下限) is ({ Count: 0 }, false, _) ? -1 : x).Where(static x => x >= 0).ToHashSet();
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 行き止まりの端 {l_残る端.Count} か所の近くのリードは {l_リード.A_本数:N0} 本で、どこかに着く端は {l_動く端.Count} か所"));
            if (l_動く端.Select(static x => x >> 1).Distinct().Count() < 2)
            {
                return p_unitig群;
            }

            var l_初め = Get_繋ぎ群(l_動く端, l_k群);
            if (l_初め.Count == 0)
            {
                return p_unitig群;
            }

            // 目印が増えなければ、集め直しても同じリードになる。確かめるのは、繋ぎの見つかった端と k だけでよい
            var l_繋ぐ端 = l_初め.SelectMany(static x => new[] { x.A_繋ぎ.A_端1, x.A_繋ぎ.A_端2, }).ToHashSet();
            var l_確かめ = l_初め;
            if (l_リード.V_足す_目印(l_端群, l_繋ぐ端, l_残る端, 2 * p_k長))
            {
                l_確かめ = l_リード.V_集める() ? Get_繋ぎ群(l_繋ぐ端, [.. l_k群.Where(x => x >= l_初め.Min(static y => y.A_k長))]) : [];
            }

            var l_確かめの表 = l_確かめ.ToDictionary(static x => x.A_繋ぎ.A_端1, static x => x.A_繋ぎ);
            var l_繋ぎ群 = l_初め.Where(x => l_確かめの表.TryGetValue(x.A_繋ぎ.A_端1, out var l_後) && l_後.A_端2 == x.A_繋ぎ.A_端2 && l_後.A_間 == x.A_繋ぎ.A_間).ToList();
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 行き止まりの間 {l_初め.Count} か所に道が見つかり、リードを集め直しても同じ道になるのは {l_繋ぎ群.Count} か所"));
            if (l_繋ぎ群.Count == 0)
            {
                return p_unitig群;
            }

            var l_kの表 = l_繋ぎ群.ToDictionary(static x => x.A_繋ぎ.A_端1, static x => x.A_k長);
            var l_結果 = PairLinkJoiner.Get_端を繋いだunitig群(p_unitig群, l_長い群, l_端群, [.. l_繋ぎ群.Select(static x => x.A_繋ぎ)], p_k長, new(StringComparer.Ordinal), p_深さを測る, p_繋いだ所, static x => FormattableString.Invariant($"行き止まりの (道のいちばん浅い k-mer が {x.A_組数} 回)"), x => FormattableString.Invariant($"k={l_kの表[x.A_端1]} に下げた"));
            return l_結果 is null ? p_unitig群 : PairLinkJoiner.Get_含まれる小片を除いたunitig群(p_unitig群, l_結果, p_k長);

            // 大きい k から順に、道の見つかった端を外しながら辿る
            List<(PairLinkJoiner.候補 A_繋ぎ, int A_k長)> Get_繋ぎ群(HashSet<int> p_辿る端, int[] p_k群)
            {
                HashSet<int> l_まだの端 = [.. p_辿る端];
                HashSet<int> l_着いてよい端 = [.. l_動く端];
                List<(PairLinkJoiner.候補, int)> l_見つけた群 = [];
                var l_切れ端群 = p_k群.Any(static x => x > C_目印の長さ) ? l_リード.Get_届く切れ端群(l_端群, p_辿る端) : [];
                foreach (var l_k長 in p_k群)
                {
                    if (l_まだの端.Count < 2)
                    {
                        break;
                    }

                    辿り l_辿り;
                    if (l_k長 == C_目印の長さ)
                    {
                        l_辿り = l_リード.Get_目印の長さの辿り(l_端群, l_着いてよい端, 2 * p_k長);
                    }
                    else
                    {
                        var l_長い配列 = l_k長 == l_k群[0] ? l_リード.A_最大のkの長い配列 : l_長い群.SelectMany(x => Get_kmer群(x, l_k長)).Select(static x => x.A_正規).ToHashSet(KmerComparer.S_共通);
                        l_辿り = new 辿り(l_端群, l_長い配列, l_着いてよい端, Get_数(l_切れ端群, l_長い配列, l_k長, p_スレッド数), l_k長, 2 * p_k長);
                    }

                    var l_見つかった端 = V_辿る(l_辿り, l_まだの端, l_k長, p_スレッド数, l_見つけた群);
                    l_まだの端.ExceptWith(l_見つかった端);
                    l_着いてよい端.ExceptWith(l_見つかった端);
                }

                return l_見つけた群;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 別のスレッドで先に読みながら、同じ順に返す
        /// </summary>
        /// <param name="p_リード列">リード</param>
        /// <returns>リード</returns>
        private static IEnumerable<string> Get_先読み(IEnumerable<string> p_リード列)
        {
            using var l_キュー = new BlockingCollection<string[]>(C_先に読む束の数);
            using var l_中断 = new CancellationTokenSource();
            var l_読み手 = Task.Run(() =>
            {
                try
                {
                    foreach (var l_束 in p_リード列.Chunk(C_先に読む束の大きさ))
                    {
                        l_キュー.Add(l_束, l_中断.Token);
                    }
                }
                catch (OperationCanceledException)
                {
                    // 受け手が途中でやめた
                }
                finally
                {
                    l_キュー.CompleteAdding();
                }
            });
            try
            {
                foreach (var l_リード in l_キュー.GetConsumingEnumerable().SelectMany(static x => x))
                {
                    yield return l_リード;
                }

                l_読み手.GetAwaiter().GetResult();
            }
            finally
            {
                l_中断.Cancel();
                _ = Task.WhenAny(l_読み手).GetAwaiter().GetResult();
            }
        }

        /// <summary>
        /// 端の近くにあり、全 unitig の中で 1 回しか出ない目印を集める
        /// </summary>
        /// <param name="p_unitig群">すべての unitig</param>
        /// <param name="p_端群">行き止まりが末尾になる向きの配列</param>
        /// <returns>目印</returns>
        private static HashSet<ulong> Get_端の目印(List<string> p_unitig群, List<string> p_端群)
        {
            Dictionary<ulong, int> l_数 = new(KmerComparer.S_共通);
            foreach (var l_値 in p_端群.SelectMany(static x => LeftoverAssembler.Get_kmer群(x[Math.Max(0, x.Length - C_端からの上限)..], null, 0)))
            {
                l_数[l_値] = 0;
            }

            foreach (var l_値 in p_unitig群.SelectMany(static x => LeftoverAssembler.Get_kmer群(x, null, 0)).Where(l_数.ContainsKey))
            {
                l_数[l_値]++;
            }

            return l_数.Where(static x => x.Value == 1).Select(static x => x.Key).ToHashSet(KmerComparer.S_共通);
        }

        /// <summary>
        /// 1 つの k で、残る端から別の端まで辿り、ただ 1 本の道で結ばれる組を集める
        /// </summary>
        /// <param name="p_辿り">その k で辿るもの</param>
        /// <param name="p_残る端">まだ道の見つかっていない行き止まりの端</param>
        /// <param name="p_k長">辿る k 長</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <param name="p_繋ぎ群">決まった繋ぎ (ここに足す)</param>
        /// <returns>どこかに着く道が見つかった端 (小さい k では試さない)</returns>
        private static HashSet<int> V_辿る(辿り p_辿り, HashSet<int> p_残る端, int p_k長, int p_スレッド数, List<(PairLinkJoiner.候補 A_繋ぎ, int A_k長)> p_繋ぎ群)
        {
            Dictionary<int, int> l_相手 = [];
            HashSet<int> l_見つかった端 = [];
            int[] l_順の端群 = [.. p_残る端.Order()];
            var l_着く先群 = Get_端ごと(l_順の端群, p_スレッド数, x =>
            {
                var (l_着く端, l_Is外, _) = p_辿り.Get_着く端(x, C_回数の下限);
                return (l_着く端, l_Is外);
            });
            foreach (var (l_端, (l_着いた端, l_Isほか)) in l_順の端群.Zip(l_着く先群))
            {
                if (l_着いた端.Count == 0 && !l_Isほか)
                {
                    continue;
                }

                _ = l_見つかった端.Add(l_端);
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] k={p_k長} 端 {l_端} から着く端: {string.Join('・', l_着いた端)}{(l_Isほか ? " とほかの所" : string.Empty)}"));
                if (l_着いた端.Count == 1 && !l_Isほか && l_着いた端.First() >> 1 != l_端 >> 1)
                {
                    l_相手[l_端] = l_着いた端.First();
                }
            }

            int[] l_互いの端群 = [.. l_相手.Where(x => x.Key < x.Value && l_相手.GetValueOrDefault(x.Value, -1) == x.Key).Select(static x => x.Key).Order()];
            foreach (var (l_端1, l_道) in l_互いの端群.Zip(Get_端ごと(l_互いの端群, p_スレッド数, x => p_辿り.Get_道(x, l_相手[x]))))
            {
                var l_端2 = l_相手[l_端1];
                if (l_道 is var (l_間, l_回数))
                {
                    p_繋ぎ群.Add((new PairLinkJoiner.候補(l_端1, l_端2, l_回数, 0) { A_間 = l_間, A_重なり = p_k長, }, p_k長));
                }
            }

            return l_見つかった端;
        }

        /// <summary>
        /// 端ごとの計算を複数のスレッドで流し、渡した端と同じ順に結果を返す
        /// </summary>
        /// <typeparam name="T">結果の型</typeparam>
        /// <param name="p_端群">端</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <param name="p_計算">端から結果を求める手段 (同時に呼ばれる)</param>
        /// <returns>結果</returns>
        private static T[] Get_端ごと<T>(int[] p_端群, int p_スレッド数, Func<int, T> p_計算)
        {
            var l_結果群 = new T[p_端群.Length];
            _ = Parallel.For(0, p_端群.Length, new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数, }, x => l_結果群[x] = p_計算(p_端群[x]));
            return l_結果群;
        }

        /// <summary>
        /// リードの k-mer のうち、長い unitig にないものを数える
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_除く">長い unitig の k-mer (正規の値)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>k-mer (正規の値) → 回数</returns>
        private static 分けた回数 Get_数(List<string> p_リード群, HashSet<UInt128> p_除く, int p_k長, int p_スレッド数)
        {
            // 値で分けてから、組ごとに別のスレッドが数える
            var l_組の数 = Math.Max(1, p_スレッド数);
            var l_束群 = Enumerable.Range(0, l_組の数).Select(_ => Enumerable.Range(0, l_組の数).Select(static _ => new List<UInt128>()).ToArray()).ToArray();
            _ = Parallel.For(0, l_組の数, l_組 =>
            {
                for (var l_番 = l_組; l_番 < p_リード群.Count; l_番 += l_組の数)
                {
                    foreach (var l_kmer in Get_kmer群(p_リード群[l_番], p_k長))
                    {
                        var l_値 = l_kmer.A_正規;
                        if (!p_除く.Contains(l_値))
                        {
                            l_束群[l_組][分けた回数.Get_組(l_値, l_組の数)].Add(l_値);
                        }
                    }
                }
            });
            var l_表群 = new Dictionary<UInt128, int>[l_組の数];
            _ = Parallel.For(0, l_組の数, l_組 =>
            {
                l_表群[l_組] = Get_組の数([.. l_束群.Select(x => x[l_組])], KmerComparer.Get_ハッシュ, KmerComparer.S_共通);
            });
            return new 分けた回数(l_表群);
        }

        /// <summary>
        /// 同じ組に分けた値の回数を数える (別の道とみる回数の下限以上のものだけ)
        /// </summary>
        /// <typeparam name="T">値の型</typeparam>
        /// <param name="p_値群">値 (同じものも出た回数だけ入る)</param>
        /// <param name="p_ハッシュ">値を散らす手段</param>
        /// <param name="p_比較">値を比べるもの</param>
        /// <returns>値 → 回数</returns>
        private static Dictionary<T, int> Get_組の数<T>(List<List<T>> p_値群, Func<T, ulong> p_ハッシュ, IEqualityComparer<T> p_比較) where T : notnull
        {
            // ほとんどは 1 回しか出ない読み誤りなので、2 回以上出たかもしれないものだけを表に入れる
            var l_門の大きさ = System.Numerics.BitOperations.RoundUpToPowerOf2((ulong)Math.Max(64, 8L * p_値群.Sum(static x => (long)x.Count)));
            var (l_1回, l_2回) = (new ulong[l_門の大きさ / 64], new ulong[l_門の大きさ / 64]);
            foreach (var l_値 in p_値群.SelectMany(static x => x))
            {
                var l_位置 = p_ハッシュ(l_値) & (l_門の大きさ - 1);
                var l_印 = 1UL << (int)(l_位置 & 63);
                l_2回[l_位置 >> 6] |= l_1回[l_位置 >> 6] & l_印;
                l_1回[l_位置 >> 6] |= l_印;
            }

            Dictionary<T, int> l_表 = new(p_比較);
            foreach (var l_値 in p_値群.SelectMany(static x => x))
            {
                var l_位置 = p_ハッシュ(l_値) & (l_門の大きさ - 1);
                if ((l_2回[l_位置 >> 6] & (1UL << (int)(l_位置 & 63))) != 0UL)
                {
                    CollectionsMarshal.GetValueRefOrAddDefault(l_表, l_値, out _)++;
                }
            }

            return l_表.Where(static x => x.Value >= C_別の道の回数の下限).ToDictionary(p_比較);
        }

        /// <summary>
        /// 配列の k-mer を頭から順に返す (A・C・G・T のほかの文字をまたぐものは除く)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長 (63 まで)</param>
        /// <returns>k-mer</returns>
        private static IEnumerable<両向きのkmer> Get_kmer群(string p_配列, int p_k長)
        {
            var l_今 = default(両向きのkmer);
            var l_続いた数 = 0;
            foreach (var l_文字 in p_配列)
            {
                var l_ID = Util.Get_塩基ID(l_文字);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_続いた数 = 0;
                    continue;
                }

                l_今 = l_今.Get_次(l_ID - Consts.塩基ID.A, p_k長);
                if (++l_続いた数 >= p_k長)
                {
                    yield return l_今;
                }
            }
        }

        #endregion

        #region 内部型

        /// <summary>
        /// k-mer の回数の表を、値で分けた組ごとに持つもの (1 つにまとめる手間とメモリを省く)
        /// </summary>
        /// <param name="p_表群">組ごとの、k-mer (正規の値) → 回数。k-mer は <see cref="Get_組"/> の組に入れる</param>
        private sealed class 分けた回数(Dictionary<UInt128, int>[] p_表群)
        {
            #region 公開メソッド

            /// <summary>
            /// k-mer を入れる組
            /// </summary>
            /// <param name="p_値">k-mer (正規の値)</param>
            /// <param name="p_組の数">組の数</param>
            /// <returns>組の番号</returns>
            public static int Get_組(UInt128 p_値, int p_組の数)
            {
                return (int)(((KmerComparer.Get_ハッシュ(p_値) >> 32) * (ulong)p_組の数) >> 32);
            }

            /// <summary>
            /// k-mer の回数
            /// </summary>
            /// <param name="p_値">k-mer (正規の値)</param>
            /// <returns>回数 (表になければ 0)</returns>
            public int Get_回数(UInt128 p_値)
            {
                return p_表群[Get_組(p_値, p_表群.Length)].GetValueOrDefault(p_値);
            }

            #endregion
        }

        /// <summary>
        /// 行き止まりの端の近くのリードを、目印を足しながら集めるもの
        /// </summary>
        private sealed class 近くのリード
        {
            #region 内部変数

            /// <summary>
            /// いちばん大きい k の、長い unitig の k-mer (正規の値)
            /// </summary>
            private readonly HashSet<UInt128> _最大のkの長い配列;

            /// <summary>
            /// 長い unitig の 25-mer (正規の値) → 初めに出る unitig の番号と始まりの位置と、正規の値がその向きのままか
            /// </summary>
            private readonly Dictionary<ulong, (int A_番号, int A_始め, bool A_Is順)> _長い配列 = new(KmerComparer.S_共通);

            /// <summary>
            /// 端が末尾になる向きの配列 (長い unitig の順)
            /// </summary>
            private readonly List<string> _端群;

            /// <summary>
            /// 長い unitig の 25-mer を、辿るものへ渡す形にしたもの
            /// </summary>
            private HashSet<UInt128>? _長い25;

            /// <summary>
            /// 試す k のうち、いちばん大きいもの
            /// </summary>
            private readonly int _最大のk長;

            /// <summary>
            /// リードの対
            /// </summary>
            private readonly IEnumerable<リードの対> _対群;

            /// <summary>
            /// スレッド数
            /// </summary>
            private readonly int _スレッド数;

            /// <summary>
            /// もう集めた目印
            /// </summary>
            private readonly HashSet<ulong> _目印 = new(KmerComparer.S_共通);

            /// <summary>
            /// 次に集める目印
            /// </summary>
            private HashSet<ulong> _新しい目印;

            /// <summary>
            /// 集めたリード
            /// </summary>
            private readonly List<string> _リード群 = [];

            /// <summary>
            /// 25-mer (正規の値) → 回数。リードが増えたら作り直す
            /// </summary>
            private 分けた回数? _数;

            #endregion

            #region プロパティ

            /// <summary>
            /// 集めたリードの数
            /// </summary>
            public int A_本数 => this._リード群.Count;

            /// <summary>
            /// いちばん大きい k の、長い unitig の k-mer (正規の値)
            /// </summary>
            public HashSet<UInt128> A_最大のkの長い配列 => this._最大のkの長い配列;

            #endregion

            #region コンストラクタ

            /// <summary>
            /// 目印と、長い unitig の k-mer を用意する
            /// </summary>
            /// <param name="p_目印">初めの目印</param>
            /// <param name="p_端群">端が末尾になる向きの配列 (長い unitig の順)</param>
            /// <param name="p_最大のk長">試す k のうち、いちばん大きいもの</param>
            /// <param name="p_対群">リードの対 (何度か読む)</param>
            /// <param name="p_スレッド数">スレッド数</param>
            public 近くのリード(HashSet<ulong> p_目印, List<string> p_端群, int p_最大のk長, IEnumerable<リードの対> p_対群, int p_スレッド数)
            {
                this._新しい目印 = p_目印;
                this._最大のk長 = p_最大のk長;
                this._対群 = p_対群;
                this._スレッド数 = p_スレッド数;
                this._端群 = p_端群;
                this._最大のkの長い配列 = new(KmerComparer.S_共通);
                // 2 つの表は別々に作れるので、同時に作る
                Parallel.Invoke(
                    () =>
                    {
                        for (var l_番号 = 0; l_番号 < p_端群.Count; l_番号 += 2)
                        {
                            this._最大のkの長い配列.UnionWith(Get_kmer群(p_端群[l_番号], p_最大のk長).Select(static x => x.A_正規));
                        }
                    },
                    () =>
                    {
                        for (var l_番号 = 0; l_番号 < p_端群.Count; l_番号 += 2)
                        {
                            foreach (var (l_値, l_末尾, l_Is順) in Get_目印の長さのkmer群(p_端群[l_番号]))
                            {
                                _ = this._長い配列.TryAdd(l_値, (l_番号, l_末尾 - C_目印の長さ, l_Is順));
                            }
                        }
                    });

            }

            #endregion

            #region 公開メソッド

            /// <summary>
            /// 新しい目印を持ち、まだ集めていない対のリードのうち、長い unitig に乗りきらないものを集める (使えない塩基は N にする)
            /// </summary>
            /// <returns>リードの数が上限に収まったか</returns>
            public bool V_集める()
            {
                var l_束群 = Enumerable.Range(0, this._スレッド数).Select(static _ => new List<string>()).ToArray();
                var l_数えた = this._リード群.Count;
                ReadPipeline.V_実行(this._スレッド数, this._スレッド数 * 64, this._対群, (l_対, l_ワーカー番号) =>
                {
                    if (Volatile.Read(ref l_数えた) > C_集めるリードの上限)
                    {
                        return;
                    }

                    var (l_Is順の新しい, l_Is順の前の) = this.Get_目印の有無(l_対.A_順リード);
                    var (l_Is逆の新しい, l_Is逆の前の) = l_Is順の前の ? (false, false) : this.Get_目印の有無(l_対.A_逆リード);
                    if (l_Is順の前の || l_Is逆の前の || (!l_Is順の新しい && !l_Is逆の新しい))
                    {
                        return;
                    }

                    foreach (var (l_リード, l_クオリティ) in new[] { (l_対.A_順リード, l_対.A_順クオリティ), (l_対.A_逆リード, l_対.A_逆クオリティ), })
                    {
                        var l_使う配列 = l_クオリティ.Length == 0 ? l_リード : string.Create(l_リード.Length, (l_リード, l_クオリティ, l_対.A_品質の下限), static (l_先, l_元) =>
                        {
                            for (var l_位置 = 0; l_位置 < l_先.Length; l_位置++)
                            {
                                l_先[l_位置] = l_元.l_クオリティ[l_位置] < l_元.A_品質の下限 ? 'N' : l_元.l_リード[l_位置];
                            }
                        });
                        if (!this.Is乗りきる(l_使う配列) && Interlocked.Increment(ref l_数えた) <= C_集めるリードの上限)
                        {
                            l_束群[l_ワーカー番号].Add(l_使う配列);
                        }
                    }
                });
                this._目印.UnionWith(this._新しい目印);
                this._新しい目印 = [];
                if (l_数えた > C_集めるリードの上限)
                {
                    return false;
                }

                if (l_束群.Any(static x => x.Count > 0))
                {
                    this._リード群.AddRange(l_束群.SelectMany(static x => x));
                    this._数 = null;
                }

                return true;
            }

            /// <summary>
            /// 端から 25-mer で辿れる所まで、目印を伸ばす
            /// </summary>
            /// <param name="p_端群">端が末尾になる向きの配列 (長い unitig の順)</param>
            /// <param name="p_端">辿る端</param>
            /// <param name="p_着いてよい端">着いてよい端</param>
            /// <param name="p_頭の近く">端の近くとみる長さ (塩基)</param>
            /// <returns>目印が増えたか</returns>
            public bool V_足す_目印(List<string> p_端群, HashSet<int> p_端, HashSet<int> p_着いてよい端, int p_頭の近く)
            {
                var l_辿り = this.Get_目印の長さの辿り(p_端群, p_着いてよい端, p_頭の近く);
                HashSet<ulong> l_足す群 = new(KmerComparer.S_共通);
                _ = Get_端ごと([.. p_端], this._スレッド数, l_端 =>
                {
                    // 辿った k-mer は多いので、端ごとに残さず、その場で 1 つの集合に合わせる
                    var l_新しい群 = l_辿り.Get_着く端(l_端, C_別の道の回数の下限).A_辿った群.Select(static x => (ulong)x.A_正規).Where(x => !this._目印.Contains(x)).ToList();
                    lock (l_足す群)
                    {
                        l_足す群.UnionWith(l_新しい群);
                    }

                    return true;
                });
                this._新しい目印 = l_足す群;
                return this._新しい目印.Count > 0;
            }

            /// <summary>
            /// 25-mer で端から辿るものを作る
            /// </summary>
            /// <param name="p_端群">端が末尾になる向きの配列 (長い unitig の順)</param>
            /// <param name="p_着いてよい端">着いてよい端</param>
            /// <param name="p_頭の近く">端の近くとみる長さ (塩基)</param>
            /// <returns>辿るもの</returns>
            public 辿り Get_目印の長さの辿り(List<string> p_端群, HashSet<int> p_着いてよい端, int p_頭の近く)
            {
                this._長い25 ??= this._長い配列.Keys.Select(static x => (UInt128)x).ToHashSet(KmerComparer.S_共通);
                return new 辿り(p_端群, this._長い25, p_着いてよい端, this.Get_数(), C_目印の長さ, p_頭の近く);
            }

            /// <summary>
            /// 集めたリードから、端から 25-mer で届く範囲だけを切り出す
            /// </summary>
            /// <remarks>
            /// 大きい k で 2 回以上出る k-mer の 25-mer は、どれも 2 回以上出るか、長い unitig にある。
            /// そこで、いちばん大きい k の並びごとに、最後の 25-mer がそのどちらかである限り進み、並びごと長い unitig に入ったら止まる。
            /// それより小さい k の道は、長い unitig に入るのがこれより早いので、大きい k で辿る道はすべてその中に収まる。
            /// </remarks>
            /// <param name="p_端群">端が末尾になる向きの配列 (長い unitig の順)</param>
            /// <param name="p_端">辿る端</param>
            /// <returns>切り出した配列</returns>
            public List<string> Get_届く切れ端群(List<string> p_端群, HashSet<int> p_端)
            {
                var l_数 = this.Get_数();
                // 届いた 25-mer と見た並びは、25-mer の値で組に分けて持ち、組ごとに別のスレッドが足す
                var l_届く群 = Enumerable.Range(0, this._スレッド数).Select(static _ => new HashSet<ulong>(KmerComparer.S_共通)).ToArray();
                // 端の配列の中から始まる k-mer のために、端の手前の 25-mer も入れる
                foreach (var l_値 in p_端.SelectMany(x => LeftoverAssembler.Get_kmer群(p_端群[x][^Math.Min(p_端群[x].Length, 2 * this._最大のk長)..], null, 0)))
                {
                    _ = l_届く群[分けた回数.Get_組(l_値, this._スレッド数)].Add(l_値);
                }

                if (!Is届いた(this._最大のk長))
                {
                    _ = Is届いた(C_目印の長さ);
                }

                var l_束群 = Enumerable.Range(0, this._スレッド数).Select(static _ => new List<string>()).ToArray();
                _ = Parallel.For(0, this._スレッド数, l_組 =>
                {
                    for (var l_番 = l_組; l_番 < this._リード群.Count; l_番 += this._スレッド数)
                    {
                        var l_リード = this._リード群[l_番];
                        var (l_始め, l_終わり) = (0, 0);
                        foreach (var (l_値, l_末尾, _) in Get_目印の長さのkmer群(l_リード))
                        {
                            if (!l_届く群[分けた回数.Get_組(l_値, this._スレッド数)].Contains(l_値))
                            {
                                continue;
                            }

                            if (l_末尾 != l_終わり + 1)
                            {
                                V_足す(l_リード, l_始め, l_終わり);
                                l_始め = l_末尾 - C_目印の長さ;
                            }

                            l_終わり = l_末尾;
                        }

                        V_足す(l_リード, l_始め, l_終わり);
                    }

                    void V_足す(string p_リード, int p_始め, int p_終わり)
                    {
                        if (p_終わり - p_始め > C_目印の長さ)
                        {
                            l_束群[l_組].Add(p_リード[p_始め..p_終わり]);
                        }
                    }
                });
                return [.. l_束群.SelectMany(static x => x)];

                // 決まった長さの並びごとに進み、届いた 25-mer を足す。並びの数が上限を超えたら false (25-mer だけで見るときは上限なし)
                bool Is届いた(int p_並びの長さ)
                {
                    var l_Is並びで見る = p_並びの長さ > C_目印の長さ;
                    var l_見た群 = Enumerable.Range(0, this._スレッド数).Select(static _ => new HashSet<両向きのkmer>(KmerComparer.S_共通)).ToArray();
                    List<両向きのkmer> l_今 = [.. p_端.Order().Select(x => Get_kmer群(p_端群[x][^p_並びの長さ..], p_並びの長さ).First())];
                    foreach (var l_始め in l_今)
                    {
                        _ = l_見た群[分けた回数.Get_組(Get_最後の目印(l_始め, p_並びの長さ), this._スレッド数)].Add(l_始め);
                    }

                    for (var l_歩数 = 0; l_歩数 <= C_長さの上限 && l_今.Count > 0; l_歩数++)
                    {
                        // 小さい層は 1 本で調べる
                        var l_分ける数 = l_今.Count < C_分けて調べる層の大きさ ? 1 : this._スレッド数;
                        var l_候補群 = new List<(両向きのkmer A_並び, ulong A_値)>[l_分ける数][];
                        _ = Parallel.For(0, l_分ける数, x => l_候補群[x] = Get_次の候補群(l_今, (int)((long)l_今.Count * x / l_分ける数), (int)((long)l_今.Count * (x + 1) / l_分ける数)));
                        var l_次の層群 = new List<両向きのkmer>[this._スレッド数];
                        _ = Parallel.For(0, this._スレッド数, new ParallelOptions { MaxDegreeOfParallelism = l_分ける数, }, l_組 => l_次の層群[l_組] = Get_足した並び(l_候補群.SelectMany(x => x[l_組]), l_組));
                        if (l_Is並びで見る && l_見た群.Sum(static x => x.Count) > C_並びで探す数の上限)
                        {
                            return false;
                        }

                        l_今 = [.. l_次の層群.SelectMany(static x => x)];
                    }

                    return true;

                    // 層の一部から 1 塩基先の並びのうち、最後の 25-mer がリードか長い unitig にあるものを、入れる組ごとに分ける
                    List<(両向きのkmer A_並び, ulong A_値)>[] Get_次の候補群(List<両向きのkmer> p_層, int p_始め, int p_終わり)
                    {
                        var l_候補 = Enumerable.Range(0, this._スレッド数).Select(static _ => new List<(両向きのkmer, ulong)>()).ToArray();
                        for (var l_番 = p_始め; l_番 < p_終わり; l_番++)
                        {
                            for (var l_塩基 = 0; l_塩基 < 4; l_塩基++)
                            {
                                var l_次 = p_層[l_番].Get_次(l_塩基, p_並びの長さ);
                                var l_値 = Get_最後の目印(l_次, p_並びの長さ);
                                if (l_数.Get_回数(l_値) > 0 || this._長い配列.ContainsKey(l_値))
                                {
                                    l_候補[分けた回数.Get_組(l_値, this._スレッド数)].Add((l_次, l_値));
                                }
                            }
                        }

                        return l_候補;
                    }

                    // まだ見ていない並びを足し、その先へ進むものを返す
                    List<両向きのkmer> Get_足した並び(IEnumerable<(両向きのkmer A_並び, ulong A_値)> p_候補群, int p_組)
                    {
                        List<両向きのkmer> l_次の層 = [];
                        foreach (var (l_次, l_値) in p_候補群)
                        {
                            if (!l_見た群[p_組].Add(l_次))
                            {
                                continue;
                            }

                            _ = l_届く群[p_組].Add(l_値);
                            if (!l_Is並びで見る || !this._最大のkの長い配列.Contains(l_次.A_正規))
                            {
                                l_次の層.Add(l_次);
                            }
                        }

                        return l_次の層;
                    }
                }
            }

            #endregion

            #region 内部メソッド

            /// <summary>
            /// 並びの最後の 25-mer
            /// </summary>
            /// <param name="p_並び">並び</param>
            /// <param name="p_長さ">並びの長さ</param>
            /// <returns>正規の値</returns>
            private static ulong Get_最後の目印(両向きのkmer p_並び, int p_長さ)
            {
                return Math.Min((ulong)p_並び.A_順 & ((1UL << (2 * C_目印の長さ)) - 1), (ulong)(p_並び.A_逆 >> (2 * (p_長さ - C_目印の長さ))));
            }

            /// <summary>
            /// 決まった間隔の位置と最後の位置に、新しい目印と、もう集めた目印があるか
            /// </summary>
            /// <param name="p_リード">リード</param>
            /// <returns>新しい目印があるか、もう集めた目印があるか</returns>
            private (bool A_Is新しい, bool A_Is前の) Get_目印の有無(string p_リード)
            {
                var (l_Is新しい, l_数, l_最後の値) = (false, 0, 0UL);
                foreach (var (l_値, _, _) in Get_目印の長さのkmer群(p_リード))
                {
                    l_最後の値 = l_値;
                    if (l_数++ % C_目印を探す間隔 != 0)
                    {
                        continue;
                    }

                    if (this._目印.Contains(l_値))
                    {
                        return (false, true);
                    }

                    l_Is新しい |= this._新しい目印.Contains(l_値);
                }

                return l_数 == 0 ? (false, false) : (l_Is新しい || this._新しい目印.Contains(l_最後の値), this._目印.Contains(l_最後の値));
            }

            /// <summary>
            /// 長い unitig に乗りきり、どの k でも道に関わらないリードか
            /// </summary>
            /// <remarks>
            /// 大きい k の k-mer がすべて長い unitig にあれば、それより小さい k の k-mer もすべてある。
            /// </remarks>
            /// <param name="p_配列">使えない塩基を N にしたリード</param>
            /// <returns>乗りきれば true</returns>
            private bool Is乗りきる(string p_配列)
            {
                // ほとんどのリードは 1 本の unitig にそのまま乗るので、初めの 25-mer の位置で文字列を比べる
                if (p_配列.Length >= this._最大のk長 && Get_目印の長さのkmer群(p_配列).FirstOrDefault() is (var l_値, C_目印の長さ, var l_Is順) && this._長い配列.TryGetValue(l_値, out var l_所))
                {
                    var l_相手 = this._端群[l_Is順 == l_所.A_Is順 ? l_所.A_番号 : l_所.A_番号 + 1];
                    var l_始め = l_Is順 == l_所.A_Is順 ? l_所.A_始め : l_相手.Length - l_所.A_始め - C_目印の長さ;
                    if (l_始め + p_配列.Length <= l_相手.Length && l_相手.AsSpan(l_始め, p_配列.Length).SequenceEqual(p_配列))
                    {
                        return true;
                    }
                }

                return p_配列.Split('N').Where(static x => x.Length >= C_目印の長さ).All(x => x.Length >= this._最大のk長 && Get_kmer群(x, this._最大のk長).All(y => this._最大のkの長い配列.Contains(y.A_正規)));
            }

            /// <summary>
            /// 25-mer の回数の表 (2 回以上のものだけ)
            /// </summary>
            /// <returns>25-mer (正規の値) → 回数</returns>
            private 分けた回数 Get_数()
            {
                // 出た 25-mer を全部並べたものは大きいので、残さずに、リードが増えるたびに数え直す
                this._数 ??= new 分けた回数(Get_表群());
                return this._数;

                Dictionary<UInt128, int>[] Get_表群()
                {
                    var l_分けた群 = Enumerable.Range(0, this._スレッド数).Select(_ => Enumerable.Range(0, this._スレッド数).Select(static _ => new List<ulong>()).ToArray()).ToArray();
                    _ = Parallel.For(0, this._スレッド数, l_番目 =>
                    {
                        for (var l_番 = l_番目; l_番 < this._リード群.Count; l_番 += this._スレッド数)
                        {
                            foreach (var (l_値, _, _) in Get_目印の長さのkmer群(this._リード群[l_番]))
                            {
                                if (!this._長い配列.ContainsKey(l_値))
                                {
                                    l_分けた群[l_番目][分けた回数.Get_組(l_値, this._スレッド数)].Add(l_値);
                                }
                            }
                        }
                    });
                    var l_表群 = new Dictionary<UInt128, int>[this._スレッド数];
                    _ = Parallel.For(0, this._スレッド数, l_組 => l_表群[l_組] = Get_組の数([.. l_分けた群.Select(x => x[l_組])], static x => KmerComparer.Get_ハッシュ(x), KmerComparer.S_共通).ToDictionary(static x => (UInt128)x.Key, static x => x.Value, KmerComparer.S_共通));
                    return l_表群;
                }
            }

            /// <summary>
            /// 25-mer を頭から順に返す (A・C・G・T のほかの文字をまたぐものは除く)
            /// </summary>
            /// <param name="p_配列">配列</param>
            /// <returns>正規の値と、その終わりの位置 (次の塩基の番号) と、正規の値が配列の向きのままか</returns>
            private static IEnumerable<(ulong A_値, int A_末尾, bool A_Is順)> Get_目印の長さのkmer群(string p_配列)
            {
                var (l_順, l_逆, l_続いた数) = (0UL, 0UL, 0);
                for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
                {
                    var l_値 = Util.Get_塩基ID(p_配列[l_位置]) - Consts.塩基ID.A;
                    if (l_値 is < 0 or > 3)
                    {
                        l_続いた数 = 0;
                        continue;
                    }

                    l_順 = ((l_順 << 2) | (uint)l_値) & ((1UL << (2 * C_目印の長さ)) - 1);
                    l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_目印の長さ - 1)));
                    if (++l_続いた数 >= C_目印の長さ)
                    {
                        yield return (Math.Min(l_順, l_逆), l_位置 + 1, l_順 < l_逆);
                    }
                }
            }

            #endregion
        }

        /// <summary>
        /// 1 つの k で、集めたリードの k-mer を端から辿るもの
        /// </summary>
        private sealed class 辿り
        {
            #region 内部変数

            /// <summary>
            /// k 長
            /// </summary>
            private readonly int _k長;

            /// <summary>
            /// 端が末尾になる向きの配列 (長い unitig の順)
            /// </summary>
            private readonly List<string> _端群;

            /// <summary>
            /// 長い unitig の k-mer (正規の値)
            /// </summary>
            private readonly HashSet<UInt128> _長い配列;

            /// <summary>
            /// リードの k-mer のうち、長い unitig にないもの (正規の値) → 回数
            /// </summary>
            private readonly 分けた回数 _数;

            /// <summary>
            /// 外から入ったときに最初に着く k-mer → 端 (2 つの端で同じなら -1)
            /// </summary>
            private readonly Dictionary<両向きのkmer, int> _頭 = new(KmerComparer.S_共通);

            /// <summary>
            /// 端の近くの k-mer (正規の値) → 端
            /// </summary>
            private readonly Dictionary<UInt128, int> _頭の近く = new(KmerComparer.S_共通);

            #endregion

            #region コンストラクタ

            /// <summary>
            /// 端の表を作る
            /// </summary>
            /// <param name="p_端群">端が末尾になる向きの配列 (長い unitig の順)</param>
            /// <param name="p_長い配列">長い unitig の k-mer (正規の値)</param>
            /// <param name="p_残る端">着いてよい行き止まりの端</param>
            /// <param name="p_数">近くのリードの k-mer のうち、長い unitig にないもの (正規の値) → 回数</param>
            /// <param name="p_k長">辿る k 長</param>
            /// <param name="p_頭の近く">端の近くとみる長さ (塩基)</param>
            public 辿り(List<string> p_端群, HashSet<UInt128> p_長い配列, HashSet<int> p_残る端, 分けた回数 p_数, int p_k長, int p_頭の近く)
            {
                this._k長 = p_k長;
                this._端群 = p_端群;
                this._長い配列 = p_長い配列;
                this._数 = p_数;
                // 端 e の配列に外から入ると、逆の向き (e ^ 1) の配列の頭に着く
                foreach (var l_端 in p_残る端.Order())
                {
                    var l_頭から = p_端群[l_端 ^ 1];
                    foreach (var l_kmer in Get_kmer群(l_頭から[..Math.Min(l_頭から.Length, p_頭の近く + p_k長)], p_k長))
                    {
                        _ = this._頭の近く.TryAdd(l_kmer.A_正規, l_端);
                    }

                    var l_最初 = this.Get_頭のkmer(l_端);
                    this._頭[l_最初] = this._頭.ContainsKey(l_最初) ? -1 : l_端;
                }
            }

            #endregion

            #region 公開メソッド

            /// <summary>
            /// 端から、下限以上の k-mer を辿って着く端を調べる
            /// </summary>
            /// <param name="p_端">端</param>
            /// <param name="p_下限">回数の下限</param>
            /// <returns>着いた端と、ほかの所 (長い unitig の途中) に入るか辿る数が多すぎるかと、辿った k-mer</returns>
            public (HashSet<int> A_着いた端, bool A_Isほか, HashSet<両向きのkmer> A_辿った群) Get_着く端(int p_端, int p_下限)
            {
                HashSet<int> l_着いた端 = [];
                HashSet<int> l_近くに入った端 = [];
                var l_始め = this.Get_末尾のkmer(p_端);
                HashSet<両向きのkmer> l_見た = new(KmerComparer.S_共通) { l_始め, };
                List<両向きのkmer> l_今 = [l_始め];
                var l_Isほか = false;
                for (var l_歩数 = 0; l_歩数 <= C_長さの上限 && l_今.Count > 0 && !l_Isほか; l_歩数++)
                {
                    List<両向きのkmer> l_次の層 = [];
                    foreach (var l_次 in l_今.SelectMany(x => Enumerable.Range(0, 4).Select(y => x.Get_次(y, this._k長))))
                    {
                        if (!this._長い配列.Contains(l_次.A_正規))
                        {
                            if (this._数.Get_回数(l_次.A_正規) >= p_下限 && l_見た.Add(l_次))
                            {
                                l_次の層.Add(l_次);
                            }
                        }
                        else if (this._頭.TryGetValue(l_次, out var l_端) && l_端 >= 0)
                        {
                            _ = l_着いた端.Add(l_端);
                        }
                        else if (this._頭の近く.TryGetValue(l_次.A_正規, out var l_近い端))
                        {
                            _ = l_近くに入った端.Add(l_近い端);
                        }
                        else
                        {
                            l_Isほか = true;
                        }
                    }

                    l_Isほか |= l_見た.Count > C_辿る数の上限;
                    l_今 = l_次の層;
                }

                // 相手の頭と、頭の近くの両方に入る道は、頭の近くの読み誤りとみる。近くだけに入るなら、相手が決まらない
                return (l_着いた端, l_Isほか || !l_近くに入った端.IsSubsetOf(l_着いた端), l_見た);
            }

            /// <summary>
            /// 2 つの端の間の道が、浅い k-mer まで入れてもただ 1 本なら返す
            /// </summary>
            /// <param name="p_端1">始めの端</param>
            /// <param name="p_端2">終わりの端</param>
            /// <returns>端 1 の後ろに足す塩基 (端 2 の配列の頭の k 塩基まで) と、道の k-mer の回数の最小 (1 本に決まらなければ null)</returns>
            public (string A_間, int A_回数)? Get_道(int p_端1, int p_端2)
            {
                var (l_始め, l_終わり) = (this.Get_末尾のkmer(p_端1), this.Get_頭のkmer(p_端2));
                var (l_道, _) = PairLinkJoiner.Get_ただ1つの道(l_始め, l_終わり, x => Get_隣(x, true), x => Get_隣(x, false), static _ => 1, C_長さの上限);
                return l_道 is null ? null : (string.Concat(l_道.Append(l_終わり).Select(static x => Consts.塩基文字[x.A_末尾])), l_道.Select(x => this._数.Get_回数(x.A_正規)).DefaultIfEmpty(C_回数の下限).Min());

                IEnumerable<両向きのkmer> Get_隣(両向きのkmer p_kmer, bool p_Is後ろ)
                {
                    for (var l_塩基 = 0; l_塩基 < 4; l_塩基++)
                    {
                        var l_隣 = p_Is後ろ ? p_kmer.Get_次(l_塩基, this._k長) : p_kmer.Get_前(l_塩基, this._k長);
                        if (l_隣 == (p_Is後ろ ? l_終わり : l_始め) || this._数.Get_回数(l_隣.A_正規) >= C_別の道の回数の下限)
                        {
                            yield return l_隣;
                        }
                    }
                }
            }

            #endregion

            #region 内部メソッド

            /// <summary>
            /// 端の配列の最後の k-mer
            /// </summary>
            /// <param name="p_端">端</param>
            /// <returns>k-mer</returns>
            private 両向きのkmer Get_末尾のkmer(int p_端)
            {
                return Get_kmer群(this._端群[p_端][^this._k長..], this._k長).First();
            }

            /// <summary>
            /// 端に外から入ったときの、最初の k-mer
            /// </summary>
            /// <param name="p_端">端</param>
            /// <returns>k-mer</returns>
            private 両向きのkmer Get_頭のkmer(int p_端)
            {
                return Get_kmer群(this._端群[p_端 ^ 1][..this._k長], this._k長).First();
            }

            #endregion
        }

        #endregion
    }
}
