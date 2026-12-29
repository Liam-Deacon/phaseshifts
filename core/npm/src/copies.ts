// Atom and Potential own their arrays. Keep one private copy for the solver,
// since freezing the record cannot prevent edits to typed array elements.
const saved = new WeakMap<object, object>();

export function keep(record: object): void {
  const data: Record<string, unknown> = { ...record };
  for (const [key, value] of Object.entries(data)) {
    if (value instanceof Float64Array) data[key] = value.slice();
  }
  saved.set(record, data);
  Object.freeze(record);
}

// Plain objects supplied by callers have no private record.
export function original<T extends object>(record: T): T {
  return (saved.get(record) as T | undefined) ?? record;
}
