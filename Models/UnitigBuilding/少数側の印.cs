namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 多数側を通した泡の、別の配列に書き出した少数側の印
    /// </summary>
    /// <param name="A_親番号">多数側を含む配列の番号 (1 から、見つからなければ null)</param>
    /// <param name="A_位置">親の配列の中で、最初に違う塩基の位置 (1 から、親がなければ null)</param>
    /// <param name="A_割合">少数側の割合</param>
    /// <param name="A_種類">違いの種類</param>
    /// <param name="A_Is拾い直した">カットオフ未満で落ちていたのを、元のリードで確かめて拾い直したものか</param>
    /// <param name="A_相のブロック">元のリードの連鎖で株ごとにまとめた相のブロックの番号 (まとめていなければ null)</param>
    /// <param name="A_Is同点">相のブロックの 2 つの株の割合が近く、どちらが多いか決まらないか</param>
    /// <param name="A_Is根拠が薄い">浅い側の深さが足りず、読み誤りか本物の違いか決められないバブルを通したものか</param>
    internal sealed record 少数側の印(int? A_親番号, int? A_位置, double A_割合, 泡の種類 A_種類, bool A_Is拾い直した = false, int? A_相のブロック = null, bool A_Is同点 = false, bool A_Is根拠が薄い = false);
}
