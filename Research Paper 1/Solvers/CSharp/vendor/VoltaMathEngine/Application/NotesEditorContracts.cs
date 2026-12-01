namespace VoltaMathEngine.Application;

public sealed class NoteTableEditor(NoteTableState table)
{
    private readonly List<List<string>> _rows = CopyRows(table);
    private NoteTableState? _stateSnapshot;
    public NoteTableState State => _stateSnapshot ??= CreateState(table);
    private static List<List<string>> CopyRows(NoteTableState? table)
    {
        ArgumentNullException.ThrowIfNull(table);
        var rows = new List<List<string>>(table.Rows.Count);
        foreach (var row in table.Rows) rows.Add(CopyRow(row));
        return rows;
    }
    private static List<string> CopyRow(IReadOnlyList<string> row)
    {
        var copy = new List<string>(row.Count);
        for (var index = 0; index < row.Count; index++) copy.Add(row[index]);
        return copy;
    }
    private NoteTableState CreateState(NoteTableState source)
    {
        var rows = new IReadOnlyList<string>[_rows.Count];
        for (var rowIndex = 0; rowIndex < _rows.Count; rowIndex++) rows[rowIndex] = _rows[rowIndex].ToArray();
        return new NoteTableState(source.BlockId, rows, source.IsDatasetReference, source.DatasetReference).Validate();
    }
    public void SetCell(int row, int column, string value)
    {
        if (row < 0 || row >= _rows.Count || column < 0 || column >= _rows[row].Count) throw new ArgumentOutOfRangeException(nameof(row));
        ArgumentNullException.ThrowIfNull(value); _rows[row][column] = value; _stateSnapshot = null;
    }
    public void InsertRow(int index, IReadOnlyList<string> row)
    {
        ArgumentNullException.ThrowIfNull(row); if (index < 0 || index > _rows.Count || (_rows.Count > 0 && row.Count != _rows[0].Count)) throw new ArgumentOutOfRangeException(nameof(index));
        _rows.Insert(index, CopyRow(row)); _stateSnapshot = null;
    }
    public void RemoveRow(int index) { if (index < 0 || index >= _rows.Count) throw new ArgumentOutOfRangeException(nameof(index)); _rows.RemoveAt(index); _stateSnapshot = null; }
}

public sealed class NoteListEditor(NoteListState list)
{
    private readonly List<string> _items = new((list ?? throw new ArgumentNullException(nameof(list))).ItemBlockIds);
    private readonly HashSet<string> _itemIds = new(list.ItemBlockIds, StringComparer.Ordinal);
    private NoteListState? _stateSnapshot;
    private string? _stateBlockId;
    public bool Numbered { get; } = list.Numbered;
    public NoteListState State(string blockId)
    {
        if (_stateSnapshot is not null && string.Equals(_stateBlockId, blockId, StringComparison.Ordinal)) return _stateSnapshot;
        var state = new NoteListState(blockId, _items.ToArray(), Numbered).Validate();
        _stateBlockId = blockId;
        return _stateSnapshot = state;
    }
    public void InsertItem(int index, string itemBlockId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(itemBlockId);
        if (index < 0 || index > _items.Count || !_itemIds.Add(itemBlockId)) throw new ArgumentOutOfRangeException(nameof(index));
        _items.Insert(index, itemBlockId); _stateSnapshot = null;
    }
    public string RemoveItem(int index)
    {
        if (index < 0 || index >= _items.Count) throw new ArgumentOutOfRangeException(nameof(index));
        var item = _items[index]; _items.RemoveAt(index); _itemIds.Remove(item); _stateSnapshot = null; return item;
    }
}
