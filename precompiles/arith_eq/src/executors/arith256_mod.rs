use super::{ArithEqData, P_256_MASK};
use crate::equations;
use precompiles_helpers::{bigint_from_u64s, bigint_to_16_chunks, bigint_to_4_u64};

const COLS: u8 = 32;

pub struct Arith256Mod {}

impl Arith256Mod {
    #[allow(dead_code)]
    pub fn calculate(
        a: &[u64; 4],
        b: &[u64; 4],
        c: &[u64; 4],
        module: &[u64; 4],
        d: &mut [u64; 4],
    ) {
        Self::prepare(a, b, c, module, Some(d));
    }
    fn prepare(
        a: &[u64; 4],
        b: &[u64; 4],
        c: &[u64; 4],
        module: &[u64; 4],
        d: Option<&mut [u64; 4]>,
    ) -> Option<ArithEqData> {
        let a = bigint_from_u64s(a);
        let b = bigint_from_u64s(b);
        let c = bigint_from_u64s(c);
        let module = bigint_from_u64s(module);

        let res = &a * &b + &c;

        // a (0..2^256-1) * b (0..2^256-1) + c (0..2^256-1) = res (0..2^512-2^256)
        // if module is small, q is large, upto 512 bits, we need divide q into two
        // numbers of 256 bits.  q = q1 * 2^256 + q0

        let q = &res / &module;
        let res = &res % &module;
        let q0 = &q & &*P_256_MASK;
        let q1 = &q >> 256;

        if let Some(d) = d {
            bigint_to_4_u64(&res, d);
            return None;
        }
        // x3 = mod(x1*y1+x2, y2)
        // a:x1 b:y1 c:x2 d: x3 module: y2
        let mut data = ArithEqData::default();
        bigint_to_16_chunks(&a, &mut data.x1);
        bigint_to_16_chunks(&b, &mut data.y1);
        bigint_to_16_chunks(&c, &mut data.x2);
        bigint_to_16_chunks(&module, &mut data.y2);
        bigint_to_16_chunks(&res, &mut data.x3);
        bigint_to_16_chunks(&q0, &mut data.q0);
        bigint_to_16_chunks(&q1, &mut data.q1);
        Some(data)
    }
    pub fn execute(a: &[u64; 4], b: &[u64; 4], c: &[u64; 4], module: &[u64; 4]) -> ArithEqData {
        let mut data = Self::prepare(a, b, c, module, None).unwrap();
        for icol in 0..COLS {
            let index = icol as usize;
            data.eq[index][0] = equations::Arith256Mod::calculate(
                icol, &data.x1, &data.y1, &data.x2, &data.y2, &data.x3, &data.q0, &data.q1,
            );

            let cin = if index > 0 { data.cout[index - 1][0] } else { 0 };
            let value = data.eq[index][0] + cin;
            if icol != COLS - 1 {
                data.cout[index][0] = value / 0x10000;
            }
            debug_assert!(
                0 == if icol == COLS - 1 { value } else { value % 0x10000 },
                "Arith256Mod residue ({index}) #:{value} cin:{cin}"
            );
        }
        data
    }
    #[cfg(feature = "test_data")]
    #[allow(dead_code)]
    pub fn verify(a: &[u64; 4], b: &[u64; 4], c: &[u64; 4], module: &[u64; 4], d: &[u64; 4]) {
        let data = Self::execute(a, b, c, module);
        data.check_ranges();
        for (i, chunk_d) in d.iter().enumerate() {
            let offset = (i + 1) * 4 - 1;
            let mut x3 = data.x3[offset] as u64;
            for j in 1..4 {
                x3 <<= 16;
                x3 += data.x3[offset - j] as u64;
            }
            assert!(*chunk_d == x3, "Arith256Mod dh[{}]:{} not match with x3:{}", i, chunk_d, x3);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ArithEqLtTableSM;

    fn assert_chunks_are_16_bit(name: &str, chunks: &[i64; 16]) {
        for (i, chunk) in chunks.iter().enumerate() {
            assert!(
                (0..=0xFFFF).contains(chunk),
                "{name}[{i}]={chunk} is outside the 16-bit chunk range"
            );
        }
    }

    fn assert_current_ranges_accept(data: &ArithEqData) {
        assert_chunks_are_16_bit("x1", &data.x1);
        assert_chunks_are_16_bit("y1", &data.y1);
        assert_chunks_are_16_bit("x2", &data.x2);
        assert_chunks_are_16_bit("y2", &data.y2);
        assert_chunks_are_16_bit("x3", &data.x3);
        assert_chunks_are_16_bit("y3", &data.y3);
        assert_chunks_are_16_bit("q0", &data.q0);
        assert_chunks_are_16_bit("q1", &data.q1);
        assert_chunks_are_16_bit("q2", &data.q2);
        assert_chunks_are_16_bit("s", &data.s);

        for (i, carry) in data.cout.iter().enumerate() {
            assert_eq!(carry[0], 0, "unexpected carry at cout[{i}][0]");
        }
    }

    fn assert_arith256_mod_equation_accepts(data: &mut ArithEqData) {
        for icol in 0..COLS {
            let index = icol as usize;
            data.eq[index][0] = crate::equations::Arith256Mod::calculate(
                icol, &data.x1, &data.y1, &data.x2, &data.y2, &data.x3, &data.q0, &data.q1,
            );

            let cin = if index > 0 { data.cout[index - 1][0] } else { 0 };
            let value = data.eq[index][0] + cin;
            if icol == COLS - 1 {
                assert_eq!(value, 0, "final arith256_mod equation residue must be zero");
            } else {
                assert_eq!(
                    value % 0x10000,
                    0,
                    "arith256_mod equation residue chunk {index} is not divisible by 2^16"
                );
                data.cout[index][0] = value / 0x10000;
            }
        }
    }

    fn current_lt_lookup_accepts_x3_comparison(data: &ArithEqData) -> bool {
        let mut prev_x3_lt = false;
        for i in 0..16 {
            let x3_lt = data.x3[i] < data.y2[i] || (data.x3[i] == data.y2[i] && prev_x3_lt);
            let delta = data.x3[i] - data.y2[i];

            let row = ArithEqLtTableSM::calculate_table_row(prev_x3_lt, x3_lt, delta);
            assert!(row <= 0x3FFFF, "LT lookup row {row} is outside the table");

            prev_x3_lt = x3_lt;
        }
        prev_x3_lt
    }

    #[test]
    fn arith256_mod_accepts_non_canonical_remainder_equal_to_modulus() {
        let mut data = ArithEqData::default();

        // 3 * 5 + 0 = 15. The canonical result modulo 5 is 0 with q0 = 3.
        data.x1[0] = 3;
        data.y1[0] = 5;
        data.y2[0] = 5;

        // Malicious alias: claim result x3 = 5 and lower quotient q0 = 2.
        // This still satisfies 3*5 - 5 - 2*5 = 0, but x3 is not in [0, y2 - 1].
        data.x3[0] = 5;
        data.q0[0] = 2;

        assert_current_ranges_accept(&data);
        assert_arith256_mod_equation_accepts(&mut data);

        let terminal_x3_lt = current_lt_lookup_accepts_x3_comparison(&data);
        // The AIR currently performs the lookup above, but does not force this terminal flag to 1.
        assert!(
            !terminal_x3_lt,
            "the witness should be non-canonical because x3 equals the modulus"
        );
    }
}
