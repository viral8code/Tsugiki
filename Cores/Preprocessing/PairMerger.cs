using System.Globalization;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.Preprocessing
{
    /// <summary>
    /// アンプリコンを丸ごと読んだデータで、末尾どうしが短く重なる R1 と R2 を 1 本に繋ぐ
    /// </summary>
    /// <remarks>
    /// アンプリコンの長さがリード長の 2 倍に近いと、同じアンプリコンの R1 と R2 はアンプリコンの真ん中で十数塩基しか重ならず、
    /// 真ん中をまたぐ k-mer がどのリードにもないので、ゲノムがアンプリコンの真ん中ごとに切れる。
    /// そこで、R1 の末尾と R2 の逆相補の先頭が C_重なりの下限 塩基以上、違いなしで重なる位置が 1 つだけの組を候補にする。
    /// 十数塩基の重なりはたまたま合うこともあるので、同じアンプリコンの組は断片の長さが同じになることを使って確かめる。
    /// R1 と R2 の先頭 C_鍵の長さ 塩基ずつ (プライマーの位置) を鍵にして候補の断片の長さを数え、その鍵で多い長さの上位 2 つ
    /// (それぞれ C_型の下限数 組以上かつ候補の C_型の下限割合 以上) に合う組だけを繋ぐ。断片化したライブラリでは鍵がばらばらで、繋がない。
    /// 繋いだ配列は R1 に書き、R2 は品質を最低にして書く (アダプターを切った組と同じく、k-mer の数えと間引きでは使わず 1 断片に 1 票。
    /// 塩基列は残すので、リードの始まりの積み上がりと鎖ごとの深さには R2 も数える)。
    /// 重なりが k-1 塩基以上ある組は、繋がなくても重なりをまたぐ k-mer がリードにあるので触らない (k-mer の数え方を変えないため)。
    /// 挿入断片がリード長より短い組 (重なりがリード全体) は、アダプターを切るほうに任せて触らない。
    /// </remarks>
    internal static class PairMerger
    {
        #region 定数

        /// <summary>
        /// 繋ぐのに要る重なりの塩基数の下限
        /// </summary>
        public const int C_重なりの下限 = 12;

        /// <summary>
        /// 鍵にする R1 と R2 の先頭の塩基数 (それぞれ)
        /// </summary>
        public const int C_鍵の長さ = 20;

        /// <summary>
        /// 繋ぐ断片の長さとみなすのに要る、その鍵とその長さの組の数の下限
        /// </summary>
        public const int C_型の下限数 = 5;

        /// <summary>
        /// 繋ぐ断片の長さとみなすのに要る、その鍵の候補の組に占める割合の下限
        /// </summary>
        public const double C_型の下限割合 = 0.2D;

        /// <summary>
        /// 1 つの鍵で繋ぐ断片の長さの数の上限
        /// </summary>
        private const int C_型の数 = 2;

        /// <summary>
        /// 繋いだリードの置き場所 (一時ディレクトリの中)
        /// </summary>
        public const string C_置き場所名 = "merged";

        /// <summary>
        /// 繋いだリードのファイル名の書式 (ライブラリの番号, 1 か 2)
        /// </summary>
        private const string C_ファイル名の書式 = "lib{0}_{1}.fastq";

        /// <summary>
        /// 一度に読んで並列に調べる組の数
        /// </summary>
        private const int C_まとめる数 = 8192;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ペアエンドのライブラリごとに組を繋ぎ、繋いだ組があればそのライブラリのリードを繋いだファイルに差し替える
        /// </summary>
        /// <param name="p_引数">実行時引数 (繋いだライブラリはパスを差し替える)</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        public static void V_繋ぐ(Parameters p_引数, string p_一時ディレクトリ)
        {
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                if (string.IsNullOrWhiteSpace(l_逆リード))
                {
                    continue;
                }

                var l_型 = Get_断片の長さの型(l_順リード, l_逆リード, p_引数.A_k長);
                if (l_型.Count == 0)
                {
                    continue;
                }

                var l_置き場所 = Path.Combine(p_一時ディレクトリ, C_置き場所名);
                _ = Directory.CreateDirectory(l_置き場所);
                var l_Is圧縮 = !中間データ置き場.A_Is有効;
                var l_拡張子 = l_Is圧縮 ? ".gz" : string.Empty;
                var l_出力1 = Path.Combine(l_置き場所, string.Format(CultureInfo.InvariantCulture, C_ファイル名の書式, l_引 + 1, 1) + l_拡張子);
                var l_出力2 = Path.Combine(l_置き場所, string.Format(CultureInfo.InvariantCulture, C_ファイル名の書式, l_引 + 1, 2) + l_拡張子);
                var (l_繋いだ数, l_総数) = V_繋ぐ_ライブラリ(l_順リード, l_逆リード, l_出力1, l_出力2, l_型, p_引数.A_k長, (char)p_引数.Get_Phredオフセット(l_引), l_Is圧縮);
                p_引数.Set_切ったリード(l_引, l_出力1, l_出力2);
                if (中間データ置き場.A_Is有効)
                {
                    中間データ置き場.V_削除(l_順リード);
                    中間データ置き場.V_削除(l_逆リード);
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] lib{l_引 + 1}: 末尾が短く重なる R1 と R2 を 1 本に繋いだ: {l_総数:N0} 組のうち {l_繋いだ数:N0} 組 (同じ位置から始まる組の断片の長さが揃うもの、{l_型.Count:N0} 通り)"));
                if (l_繋いだ数 > 0 && p_引数.A_クオリティカットオフ <= 0)
                {
                    Logger.V_出力(メッセージID.重なる組を二重に数える, FormattableString.Invariant($"lib{l_引 + 1}"));
                }
            }
        }

        /// <summary>
        /// R1 の末尾と R2 の逆相補の先頭が、違いなしで重なる長さ (下限以上でリードより短く、1 つだけのとき)
        /// </summary>
        /// <param name="p_順リード">R1 の塩基列</param>
        /// <param name="p_逆リード">R2 の塩基列</param>
        /// <returns>重なりの塩基数、なければ (2 つ以上あれば) null</returns>
        public static int? Get_重なり(string p_順リード, string p_逆リード)
        {
            var l_上限 = Math.Min(p_順リード.Length, p_逆リード.Length) - 1;
            int? l_見つけた = null;
            for (var l_重なり = C_重なりの下限; l_重なり <= l_上限; l_重なり++)
            {
                if (!Is重なる(p_順リード, p_逆リード, l_重なり))
                {
                    continue;
                }

                if (l_見つけた is not null)
                {
                    return null;
                }

                l_見つけた = l_重なり;
            }

            return l_見つけた;
        }

        /// <summary>
        /// 組の鍵 (R1 と R2 の先頭を並べたもの)、どちらかが短ければ null
        /// </summary>
        /// <param name="p_順リード">R1 の塩基列</param>
        /// <param name="p_逆リード">R2 の塩基列</param>
        /// <returns>鍵</returns>
        public static string? Get_鍵(string p_順リード, string p_逆リード)
        {
            return p_順リード.Length < C_鍵の長さ || p_逆リード.Length < C_鍵の長さ ? null : string.Concat(p_順リード.AsSpan(0, C_鍵の長さ), p_逆リード.AsSpan(0, C_鍵の長さ)).ToUpperInvariant();
        }

        /// <summary>
        /// 鍵ごとの候補の断片の長さの回数から、繋ぐ長さを選ぶ
        /// </summary>
        /// <param name="p_回数">断片の長さごとの組の数</param>
        /// <returns>繋ぐ断片の長さ (多い順に上位 2 つまで、条件に合うものだけ)</returns>
        public static List<int> Get_型(IReadOnlyDictionary<int, int> p_回数)
        {
            var l_総数 = p_回数.Values.Sum();
            return [.. p_回数.Where(x => x.Value >= C_型の下限数 && x.Value >= C_型の下限割合 * l_総数).OrderByDescending(static x => x.Value).ThenBy(static x => x.Key).Take(C_型の数).Select(static x => x.Key)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// R1 の末尾 p_重なり 塩基と、R2 の逆相補の先頭 p_重なり 塩基 (R2 の末尾) が完全に一致するか (N は違いに数える)
        /// </summary>
        private static bool Is重なる(string p_順リード, string p_逆リード, int p_重なり)
        {
            // R2 の逆相補の先頭は R2 の末尾にあたる
            var l_始め = p_順リード.Length - p_重なり;
            for (var l_番号 = 0; l_番号 < p_重なり; l_番号++)
            {
                var l_塩基 = char.ToUpperInvariant(p_順リード[l_始め + l_番号]);
                if (l_塩基 == 'N' || l_塩基 != Get_相補(char.ToUpperInvariant(p_逆リード[p_逆リード.Length - 1 - l_番号])))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 1 回目の読み: 鍵ごとに候補の断片の長さを数え、繋ぐ (鍵, 長さ) を決める
        /// </summary>
        private static HashSet<(string A_鍵, int A_長さ)> Get_断片の長さの型(string p_順リード, string p_逆リード, int p_k長)
        {
            Dictionary<string, Dictionary<int, int>> l_回数 = new(StringComparer.Ordinal);
            V_読む_組(p_順リード, p_逆リード, (l_束1, l_束2, l_組数) =>
            {
                var l_結果 = new (string? A_鍵, int A_長さ)[l_組数];
                _ = Parallel.For(0, l_組数, Get_並列(), i =>
                {
                    if (Get_重なり(l_束1[i].A_配列, l_束2[i].A_配列) is { } l_重なり && l_重なり < p_k長 - 1 && Get_鍵(l_束1[i].A_配列, l_束2[i].A_配列) is { } l_鍵)
                    {
                        l_結果[i] = (l_鍵, l_束1[i].A_配列.Length + l_束2[i].A_配列.Length - l_重なり);
                    }
                });
                foreach (var (l_鍵, l_長さ) in l_結果)
                {
                    if (l_鍵 is null)
                    {
                        continue;
                    }

                    if (!l_回数.TryGetValue(l_鍵, out var l_長さ別))
                    {
                        l_長さ別 = [];
                        l_回数[l_鍵] = l_長さ別;
                    }

                    l_長さ別[l_長さ] = l_長さ別.GetValueOrDefault(l_長さ) + 1;
                }
            });
            HashSet<(string A_鍵, int A_長さ)> l_型 = [];
            foreach (var (l_鍵, l_長さ別) in l_回数)
            {
                foreach (var l_長さ in Get_型(l_長さ別))
                {
                    _ = l_型.Add((l_鍵, l_長さ));
                }
            }

            return l_型;
        }

        /// <summary>
        /// 2 回目の読み: 型に合う組を繋いで書き出す
        /// </summary>
        private static (long A_繋いだ数, long A_総数) V_繋ぐ_ライブラリ(string p_順リード, string p_逆リード, string p_出力1, string p_出力2, HashSet<(string A_鍵, int A_長さ)> p_型, int p_k長, char p_最低の品質, bool p_Is圧縮)
        {
            using var l_書き込み1 = new FastqWriter(p_出力1, p_Is圧縮);
            using var l_書き込み2 = new FastqWriter(p_出力2, p_Is圧縮);
            var l_繋いだ数 = 0L;
            var l_総数 = 0L;
            V_読む_組(p_順リード, p_逆リード, (l_束1, l_束2, l_組数) =>
            {
                var l_重なり群 = new int?[l_組数];
                _ = Parallel.For(0, l_組数, Get_並列(), i =>
                {
                    if (Get_重なり(l_束1[i].A_配列, l_束2[i].A_配列) is { } l_重なり && l_重なり < p_k長 - 1 && Get_鍵(l_束1[i].A_配列, l_束2[i].A_配列) is { } l_鍵
                        && p_型.Contains((l_鍵, l_束1[i].A_配列.Length + l_束2[i].A_配列.Length - l_重なり)))
                    {
                        l_重なり群[i] = l_重なり;
                    }
                });
                for (var l_番号 = 0; l_番号 < Math.Max(l_束1.Count, l_束2.Count); l_番号++)
                {
                    var l_重なり = l_番号 < l_組数 ? l_重なり群[l_番号] : null;
                    if (l_重なり is { } l_長さ)
                    {
                        var (l_ID1, l_配列1, l_品質1) = l_束1[l_番号];
                        var (l_ID2, l_配列2, l_品質2) = l_束2[l_番号];
                        var l_足す配列 = Util.V_逆相補_曖昧塩基あり(l_配列2)[l_長さ..];
                        var l_足す品質 = new string([.. l_品質2.Reverse()])[l_長さ..];
                        l_書き込み1.V_書き込み(l_ID1, l_配列1 + l_足す配列, l_品質1 + l_足す品質);
                        l_書き込み2.V_書き込み(l_ID2, l_配列2, new string(p_最低の品質, l_配列2.Length));
                        l_繋いだ数++;
                        continue;
                    }

                    if (l_番号 < l_束1.Count)
                    {
                        l_書き込み1.V_書き込み(l_束1[l_番号].A_ID, l_束1[l_番号].A_配列, l_束1[l_番号].A_クオリティ);
                    }

                    if (l_番号 < l_束2.Count)
                    {
                        l_書き込み2.V_書き込み(l_束2[l_番号].A_ID, l_束2[l_番号].A_配列, l_束2[l_番号].A_クオリティ);
                    }
                }

                l_総数 += Math.Max(l_束1.Count, l_束2.Count);
            });
            return (l_繋いだ数, l_総数);
        }

        /// <summary>
        /// 組を束ごとに読み、束を渡す (第 3 引数は両方の束にある組の数)
        /// </summary>
        private static void V_読む_組(string p_順リード, string p_逆リード, Action<List<(string A_ID, string A_配列, string A_クオリティ)>, List<(string A_ID, string A_配列, string A_クオリティ)>, int> p_処理)
        {
            using var l_読み込み1 = new FastqReader(p_順リード);
            using var l_読み込み2 = new FastqReader(p_逆リード);
            var l_束1 = new List<(string A_ID, string A_配列, string A_クオリティ)>(C_まとめる数);
            var l_束2 = new List<(string A_ID, string A_配列, string A_クオリティ)>(C_まとめる数);
            while (l_読み込み1.Has続き() || l_読み込み2.Has続き())
            {
                Parallel.Invoke(() => V_読み込み_束(l_読み込み1, l_束1), () => V_読み込み_束(l_読み込み2, l_束2));
                p_処理(l_束1, l_束2, Math.Min(l_束1.Count, l_束2.Count));
            }
        }

        /// <summary>
        /// 束の数まで (ファイルの終わりまで) のレコードを読み込む
        /// </summary>
        private static void V_読み込み_束(FastqReader p_読み込み, List<(string A_ID, string A_配列, string A_クオリティ)> p_束)
        {
            p_束.Clear();
            while (p_束.Count < C_まとめる数 && p_読み込み.Has続き())
            {
                p_束.Add(p_読み込み.Get_次のレコード());
            }
        }

        /// <summary>
        /// 並列の設定
        /// </summary>
        private static ParallelOptions Get_並列()
        {
            return new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) };
        }

        /// <summary>
        /// 塩基の相補 (A・C・G・T 以外は N)
        /// </summary>
        private static char Get_相補(char p_塩基)
        {
            return p_塩基 switch
            {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                _ => 'N',
            };
        }

        #endregion
    }
}
