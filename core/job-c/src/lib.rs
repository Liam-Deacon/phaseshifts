//! `phsh-job` for C and WebAssembly, see include/phsh_job.h. Bytes come in and bytes go out, so
//! that no layout of a structure can be wrong. Rust panics do not leave these functions.

use phsh_job::{encode_request, encode_response, prepare, seal, EnergiesV1, FailureV1, PreparedV1, RequestV1, SiteV1};
use std::panic::{catch_unwind, AssertUnwindSafe};

/// `PHSH_JOB_INTERFACE` in the header. A new number for each change of the functions or the bytes.
const INTERFACE: i32 = 2;
const GOOD: i32 = 0;
const FAILURE: i32 = 1;
const BAD_BYTES: i32 = 2;
const BAD_POINTER: i32 = 3;
const PANIC: i32 = 4;

/// The rest of the bytes of a request.
struct Reader<'a>(&'a [u8]);

impl<'a> Reader<'a> {
    fn take(&mut self, count: usize) -> Option<&'a [u8]> {
        let (head, tail) = self.0.split_at_checked(count)?;
        self.0 = tail;
        Some(head)
    }

    fn four(&mut self) -> Option<[u8; 4]> {
        self.take(4)?.try_into().ok()
    }

    fn int(&mut self) -> Option<u32> {
        self.four().map(u32::from_be_bytes)
    }

    fn signed(&mut self) -> Option<i32> {
        self.four().map(i32::from_be_bytes)
    }

    fn float(&mut self) -> Option<f64> {
        self.take(8)?.try_into().ok().map(f64::from_be_bytes)
    }

    fn vector(&mut self) -> Option<[f64; 3]> {
        Some([self.float()?, self.float()?, self.float()?])
    }

    fn site(&mut self) -> Option<SiteV1> {
        let length = self.int()? as usize;
        let label = std::str::from_utf8(self.take(length)?).ok()?.to_string();
        Some(SiteV1 { label, z: self.int()?, position: self.vector()?, radius: self.float()? })
    }

    /// Takes no memory for a number of sites before their bytes are there.
    fn sites(&mut self) -> Option<Vec<SiteV1>> {
        let count = self.int()?;
        (0..count).map(|_| self.site()).collect()
    }
}

/// A request from its canonical bytes `PSQ1` (Å, eV, Hartree). None if they are too short or too
/// long, have another name, a label which is not UTF-8 or a flag which is not 0 or 1. The values
/// are checked by the job.
pub fn read_request(bytes: &[u8]) -> Option<RequestV1> {
    let mut r = Reader(bytes);
    if r.take(4)? != b"PSQ1" {
        return None;
    }
    let a = [r.vector()?, r.vector()?, r.vector()?];
    let superstructure = [[r.signed()?, r.signed()?], [r.signed()?, r.signed()?]];
    let repeats = r.int()?;
    let (bulk, overlayer) = (r.sites()?, r.sites()?);
    let energies = EnergiesV1 { start: r.float()?, step: r.float()?, count: r.int()?, vr: r.float()? };
    let l_max = r.int()?;
    let constant = match r.take(1)? {
        [0] => None,
        [1] => Some(r.float()?),
        _ => return None,
    };
    let request = RequestV1 { a, superstructure, repeats, bulk, overlayer, energies, l_max, constant };
    r.0.is_empty().then_some(request)
}

/// The bytes `PSF1`: code, stage, ids, core number, message, forbidden.
fn encode_failure(failure: &FailureV1) -> Vec<u8> {
    fn text(out: &mut Vec<u8>, text: &str) {
        out.extend((text.len() as u32).to_be_bytes());
        out.extend(text.bytes());
    }
    let mut out = b"PSF1".to_vec();
    text(&mut out, failure.code);
    text(&mut out, failure.stage);
    out.extend((failure.ids.len() as u32).to_be_bytes());
    failure.ids.iter().for_each(|id| text(&mut out, id));
    out.push(failure.core.is_some() as u8);
    out.extend(failure.core.iter().flat_map(|core| core.to_be_bytes()));
    text(&mut out, &failure.message);
    out.push(failure.forbidden() as u8);
    out
}

/// Why a function has no good result.
enum No {
    Failure(FailureV1),
    Bytes,
}

impl From<FailureV1> for No {
    fn from(failure: FailureV1) -> Self {
        No::Failure(failure)
    }
}

fn usable<T>(pointer: *const T, length: usize) -> bool {
    !pointer.is_null() && pointer.is_aligned() && length <= isize::MAX as usize / size_of::<T>()
}

/// Calls `calculate` and writes its bytes, or the ones of its failure, into `result`, which is
/// null before. Gives the status.
///
/// # Safety
/// `result` must be writable.
unsafe fn status(result: *mut *mut Vec<u8>, calculate: impl FnOnce() -> Result<Option<Vec<u8>>, No>) -> i32 {
    let (status, bytes) = match catch_unwind(AssertUnwindSafe(calculate)) {
        Ok(Ok(bytes)) => (GOOD, bytes),
        Ok(Err(No::Failure(failure))) => (FAILURE, Some(encode_failure(&failure))),
        Ok(Err(No::Bytes)) => (BAD_BYTES, None),
        Err(_) => (PANIC, None),
    };
    if let Some(bytes) = bytes {
        result.write(Box::into_raw(Box::new(bytes)));
    }
    status
}

/// The number of this interface.
#[no_mangle]
pub extern "C" fn phsh_job_interface() -> i32 {
    INTERFACE
}

/// The sealed request, or the failure.
///
/// # Safety
/// `request` must have `length` bytes (no unit) and `result` must be writable.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_seal(request: *const u8, length: usize, result: *mut *mut Vec<u8>) -> i32 {
    if !usable(result, 1) {
        return BAD_POINTER;
    }
    result.write(std::ptr::null_mut());
    if !usable(request, length) {
        return BAD_POINTER;
    }
    let bytes = std::slice::from_raw_parts(request, length);
    status(result, || Ok(Some(encode_request(&seal(&read_request(bytes).ok_or(No::Bytes)?)?))))
}

/// What all trials of a sealed request share, in `prepared`.
///
/// # Safety
/// `request` must have `length` bytes (no unit), `prepared` and `failure` must be writable.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_prepare(
    request: *const u8,
    length: usize,
    prepared: *mut *mut PreparedV1,
    failure: *mut *mut Vec<u8>,
) -> i32 {
    if !(usable(prepared, 1) && usable(failure, 1)) {
        return BAD_POINTER;
    }
    prepared.write(std::ptr::null_mut());
    failure.write(std::ptr::null_mut());
    if !usable(request, length) {
        return BAD_POINTER;
    }
    let bytes = std::slice::from_raw_parts(request, length);
    status(failure, || {
        let job = prepare(&read_request(bytes).ok_or(No::Bytes)?)?;
        prepared.write(Box::into_raw(Box::new(job)));
        Ok(None)
    })
}

/// The tables of one trial as bytes `PSR1`, or the failure.
///
/// # Safety
/// `prepared` must come from `phsh_job_prepare`, `positions` must have 3 `atoms` numbers in Å and
/// `result` must be writable.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_evaluate(
    prepared: *const PreparedV1,
    positions: *const f64,
    atoms: usize,
    result: *mut *mut Vec<u8>,
) -> i32 {
    if !usable(result, 1) {
        return BAD_POINTER;
    }
    result.write(std::ptr::null_mut());
    let positions = positions.cast::<[f64; 3]>();
    if !(usable(prepared, 1) && usable(positions, atoms)) {
        return BAD_POINTER;
    }
    let (job, positions) = (&*prepared, std::slice::from_raw_parts(positions, atoms));
    status(result, || Ok(Some(encode_response(&job.evaluate(positions)?))))
}

/// The bytes of a result, null for null.
///
/// # Safety
/// `bytes` must be a result which is not freed, or null.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_data(bytes: *const Vec<u8>) -> *const u8 {
    bytes.as_ref().map_or(std::ptr::null(), |bytes| bytes.as_ptr())
}

/// The number of bytes of a result, 0 for null.
///
/// # Safety
/// `bytes` must be a result which is not freed, or null.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_length(bytes: *const Vec<u8>) -> usize {
    bytes.as_ref().map_or(0, Vec::len)
}

/// # Safety
/// `bytes` must be a result which is not freed, or null.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_free_bytes(bytes: *mut Vec<u8>) {
    if !bytes.is_null() {
        drop(Box::from_raw(bytes));
    }
}

/// # Safety
/// `prepared` must come from `phsh_job_prepare` and not be freed, or be null.
#[no_mangle]
pub unsafe extern "C" fn phsh_job_free_prepared(prepared: *mut PreparedV1) {
    if !prepared.is_null() {
        drop(Box::from_raw(prepared));
    }
}

/// Memory for the caller in WebAssembly, `bytes` bytes aligned for f64. Null if there is not enough.
#[cfg(target_arch = "wasm32")]
#[no_mangle]
pub extern "C" fn phsh_job_alloc(bytes: usize) -> *mut u8 {
    match std::alloc::Layout::from_size_align(bytes.max(1), 8) {
        Ok(layout) => unsafe { std::alloc::alloc(layout) },
        Err(_) => std::ptr::null_mut(),
    }
}

/// # Safety
/// `pointer` and `bytes` must come from one call of `phsh_job_alloc`.
#[cfg(target_arch = "wasm32")]
#[no_mangle]
pub unsafe extern "C" fn phsh_job_free(pointer: *mut u8, bytes: usize) {
    if !pointer.is_null() {
        std::alloc::dealloc(pointer, std::alloc::Layout::from_size_align_unchecked(bytes.max(1), 8));
    }
}
