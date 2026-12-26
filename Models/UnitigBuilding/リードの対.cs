namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// クオリティつきのリードの対
    /// </summary>
    /// <param name="A_順リード">リード 1</param>
    /// <param name="A_順クオリティ">リード 1 のクオリティ</param>
    /// <param name="A_逆リード">リード 2 (なければ空)</param>
    /// <param name="A_逆クオリティ">リード 2 のクオリティ (なければ空)</param>
    /// <param name="A_品質の下限">k-mer に使う塩基の、クオリティの文字の下限</param>
    internal readonly record struct リードの対(string A_順リード, string A_順クオリティ, string A_逆リード, string A_逆クオリティ, int A_品質の下限);
}
