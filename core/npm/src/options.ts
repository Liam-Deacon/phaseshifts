function isObject(value: unknown): boolean {
  return typeof value === "object" && value !== null;
}

// Options must have no inherited settings. Input records can be class instances.
export function checkOptions<T extends object>(
  options: T,
  allowed: readonly (keyof T & string)[],
): void {
  const prototype: unknown = isObject(options) && Object.getPrototypeOf(options);
  if (prototype !== Object.prototype && prototype !== null)
    throw new TypeError(`Pass options as a plain object. Allowed names are ${allowed.join(", ")}.`);
  checkKeys(options, allowed);
}

export function checkKeys<T extends object>(record: T, allowed: readonly (keyof T & string)[]): void {
  if (!isObject(record)) throw new TypeError(`Expected an object with fields ${allowed.join(", ")}.`);
  for (const key of Reflect.ownKeys(record)) {
    if (typeof key === "string" && allowed.some((name) => name === key)) continue;
    throw new TypeError(`Unknown option "${String(key)}". Allowed names are ${allowed.join(", ")}.`);
  }
}
