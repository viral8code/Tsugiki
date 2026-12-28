namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 読み誤りではなく本物の違い (準種や少数派の変異) とみて残した泡の記録
    /// </summary>
    /// <param name="A_多数側の道">深い側の道</param>
    /// <param name="A_少数側の道">浅い側の道 (多数側と同じ向き)</param>
    /// <param name="A_種類">違いの種類</param>
    /// <param name="A_多数側の深さ">深い側の深さ (間引く前の元のリードでの k-mer の出現回数の中央値、両鎖の合計)</param>
    /// <param name="A_少数側の深さ">浅い側の深さ</param>
    /// <param name="A_Is通した">多数側を通しで 1 本にし、少数側を別の配列として書き出すか (偽なら泡のまま残して両方の枝に印を付ける)</param>
    internal sealed record 変異の泡(string A_多数側の道, string A_少数側の道, 泡の種類 A_種類, double A_多数側の深さ, double A_少数側の深さ, bool A_Is通した)
    {
        #region プロパティ

        /// <summary>
        /// 少数側の割合 (少数側 / (多数側 + 少数側))
        /// </summary>
        public double A_割合 => this.A_少数側の深さ / Math.Max(1D, this.A_多数側の深さ + this.A_少数側の深さ);

        /// <summary>
        /// 組み上げに使う索引のカットオフ未満で落ちていた少数側を、元のリードで確かめて拾い直したものか
        /// </summary>
        public bool A_Is拾い直した { get; init; }

        /// <summary>
        /// 切ったまま残すはずの泡を、元のリードの連鎖で株ごとにまとめて通した相のブロックの番号 (1 から、まとめていなければ null)
        /// </summary>
        /// <remarks>多数側の道と少数側の道は、ブロックの最初の泡の枝の始まりから最後の泡の枝の終わりまでの、それぞれの株の道</remarks>
        public int? A_相のブロック { get; init; }

        /// <summary>
        /// 相のブロックの 2 つの株の割合が近く (少数側が 4 割以上)、どちらが多いか決まらないか
        /// </summary>
        public bool A_Is同点 { get; init; }

        /// <summary>
        /// 浅い側の深さが足りず、読み誤りか本物の違いか決められないバブルか
        /// </summary>
        public bool A_Is根拠が薄い { get; init; }

        #endregion
    }
}
