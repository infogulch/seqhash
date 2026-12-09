//! Real 2-to-1 cyclic recursive Plonky2 PLONK+FRI PCD backend over SL(2, F_{p^4}).
//!
//! One single cyclic `CircuitData` proves both:
//! - Base case (`is_merge = false`): `digest = leaf_matrix(elem)`, `count = 1`.
//! - Merge case (`is_merge = true`): verifies TWO cyclic child proofs `L` and `R`
//!   and enforces `digest = L.digest · R.digest`, `count = L.count + R.count`,
//!   and `1 <= count < 2^48` (preventing mod-p wraparound).
//!
//! Security parameters: uses `CircuitConfig::standard_recursion_config()` over `D = 2`
//! (`QuadraticExtension<GoldilocksField>`), giving ~100-bit conjectured PLONK+FRI soundness
//! (28 FRI queries × 3 rate bits + 16 PoW bits; ~58-bit provable Johnson bound) with
//! `zero_knowledge = false` (non-ZK; proofs do not hide witnesses).
//!
//! Every leaf proof, internal node proof, migrated shard proof, and folded light-client
//! proof shares the exact same proof type and O(1) verifier key.

use crate::backend::PcdBackend;
use crate::sl2::{LeafElem, MatSL2Target, Statement, F, MAX_COUNT};
use anyhow::{anyhow, ensure, Result};
use plonky2::field::types::Field;
use plonky2::gates::constant::ConstantGate;
use plonky2::gates::noop::NoopGate;
use plonky2::iop::target::{BoolTarget, Target};
use plonky2::iop::witness::{PartialWitness, WitnessWrite};
use plonky2::plonk::circuit_builder::CircuitBuilder;
use plonky2::plonk::circuit_data::{
    CircuitConfig, CircuitData, CommonCircuitData, VerifierCircuitTarget,
};
use plonky2::plonk::config::PoseidonGoldilocksConfig;
use plonky2::plonk::proof::{ProofWithPublicInputs, ProofWithPublicInputsTarget};
use plonky2::recursion::cyclic_recursion::check_cyclic_proof_verifier_data;
use plonky2::recursion::dummy_circuit::cyclic_base_proof;

const D: usize = 2;
type C = PoseidonGoldilocksConfig;
pub type Plonky2Proof = ProofWithPublicInputs<F, C, D>;

/// Degree (log2 gates) for the 2-to-1 cyclic merge circuit.
/// Two recursive verifiers + Poseidon + SL(2, F_{p^4}) matmul fit in 2^14 = 16384 gates.
const CYCLIC_DEGREE_BITS: usize = 14;

/// Build a `CommonCircuitData` whose gate set and degree match our 2-to-1 cyclic circuit.
fn common_data_for_2to1_recursion() -> CommonCircuitData<F, D> {
    let config = CircuitConfig::standard_recursion_config();
    let builder = CircuitBuilder::<F, D>::new(config);
    let data = builder.build::<C>();

    let config = CircuitConfig::standard_recursion_config();
    let mut builder = CircuitBuilder::<F, D>::new(config);
    let proof = builder.add_virtual_proof_with_pis(&data.common);
    let verifier_data = builder.add_virtual_verifier_data(data.common.config.fri_config.cap_height);
    builder.verify_proof::<C>(&proof, &verifier_data, &data.common);
    let data = builder.build::<C>();

    let config = CircuitConfig::standard_recursion_config();
    let mut builder = CircuitBuilder::<F, D>::new(config);
    let p1 = builder.add_virtual_proof_with_pis(&data.common);
    let p2 = builder.add_virtual_proof_with_pis(&data.common);
    let vk = builder.add_virtual_verifier_data(data.common.config.fri_config.cap_height);
    builder.verify_proof::<C>(&p1, &vk, &data.common);
    builder.verify_proof::<C>(&p2, &vk, &data.common);
    // Include ConstantGate and 48-bit range_check gate types used by our cyclic circuit & dummy circuit.
    builder.add_gate(ConstantGate::new(builder.config.num_constants), vec![]);
    let rc_dummy = builder.add_virtual_target();
    builder.range_check(rc_dummy, 48);
    // Leave headroom for PublicInputGate/ConstantGate so degree_bits lands cleanly at CYCLIC_DEGREE_BITS.
    let target_gates = (1 << (CYCLIC_DEGREE_BITS - 1)) + 1;
    while builder.num_gates() < target_gates {
        builder.add_gate(NoopGate, vec![]);
    }
    builder.build::<C>().common
}

/// Real Plonky2 2-to-1 cyclic PCD prover and O(1) verifier.
pub struct Plonky2Backend {
    circuit_data: CircuitData<F, C, D>,
    dummy_proof: Plonky2Proof,
    is_merge: BoolTarget,
    leaf_elem: [Target; 4],
    left_proof: ProofWithPublicInputsTarget<D>,
    right_proof: ProofWithPublicInputsTarget<D>,
    verifier_data_target: VerifierCircuitTarget,
}

impl Plonky2Backend {
    /// Compile the 2-to-1 cyclic recursive PCD circuit (one-time setup, no trusted setup).
    pub fn build() -> Result<Self> {
        let config = CircuitConfig::standard_recursion_config();
        let mut builder = CircuitBuilder::<F, D>::new(config);

        let one = builder.one();
        let is_merge = builder.add_virtual_bool_target_safe();
        let leaf_elem: [Target; 4] = builder.add_virtual_targets(4).try_into().unwrap();

        // Register the 17 public inputs: 16 SL(2, F_{p^4}) matrix limbs + 1 count.
        let out_digest_targets = builder.add_virtual_targets(16);
        builder.register_public_inputs(&out_digest_targets);
        let out_count_target = builder.add_virtual_public_input();

        let mut common_data = common_data_for_2to1_recursion();
        let verifier_data_target = builder.add_verifier_data_public_inputs();
        common_data.num_public_inputs = builder.num_public_inputs();

        // Two cyclic child proof inputs.
        let left_proof = builder.add_virtual_proof_with_pis(&common_data);
        let right_proof = builder.add_virtual_proof_with_pis(&common_data);

        // Base case: compute E(leaf_elem) via 3 Poseidon hashes + shear-triple bijection.
        let leaf_mat = MatSL2Target::from_leaf_elem(&mut builder, leaf_elem);

        // Merge case: multiply child matrices and sum child counts.
        let left_mat = MatSL2Target::from_targets(&left_proof.public_inputs[..16]);
        let right_mat = MatSL2Target::from_targets(&right_proof.public_inputs[..16]);
        let merged_mat = MatSL2Target::mul(&mut builder, left_mat, right_mat);

        let left_count = left_proof.public_inputs[16];
        let right_count = right_proof.public_inputs[16];
        let merged_count = builder.add(left_count, right_count);

        // Select base vs. merge outputs and connect to public inputs.
        let chosen_mat = MatSL2Target::select(&mut builder, is_merge, merged_mat, leaf_mat);
        let chosen_limbs = chosen_mat.to_targets();
        for (pub_t, val_t) in out_digest_targets.iter().zip(chosen_limbs.iter()) {
            builder.connect(*pub_t, *val_t);
        }

        let chosen_count = builder.select(is_merge, merged_count, one);
        builder.connect(out_count_target, chosen_count);
        // Bound count < 2^48 so valid merged counts (2^48 + 2^48 < p) can never wrap mod Goldilocks p.
        builder.range_check(out_count_target, 48);

        // Conditionally verify both cyclic child proofs (when is_merge == true; dummy otherwise).
        builder.conditionally_verify_cyclic_proof_or_dummy::<C>(
            is_merge,
            &left_proof,
            &common_data,
        )?;
        builder.conditionally_verify_cyclic_proof_or_dummy::<C>(
            is_merge,
            &right_proof,
            &common_data,
        )?;

        // Pad past 2^(CYCLIC_DEGREE_BITS - 1) so final degree_bits matches common_data exactly.
        let target_gates = (1 << (CYCLIC_DEGREE_BITS - 1)) + 1;
        while builder.num_gates() < target_gates {
            builder.add_gate(NoopGate, vec![]);
        }

        let circuit_data = builder.build::<C>();
        assert_eq!(circuit_data.common, common_data);
        let dummy_proof = cyclic_base_proof(
            &common_data,
            &circuit_data.verifier_only,
            Default::default(),
        );

        Ok(Self {
            circuit_data,
            dummy_proof,
            is_merge,
            leaf_elem,
            left_proof,
            right_proof,
            verifier_data_target,
        })
    }

    pub fn gate_count(&self) -> usize {
        self.circuit_data.common.degree()
    }
}

impl PcdBackend for Plonky2Backend {
    type Proof = Plonky2Proof;

    fn prove_leaf(&self, elem: LeafElem) -> Result<(Statement, Self::Proof)> {
        let mut pw = PartialWitness::new();
        pw.set_bool_target(self.is_merge, false)?;
        for (t, v) in self.leaf_elem.iter().zip(elem.iter()) {
            pw.set_target(*t, *v)?;
        }
        pw.set_proof_with_pis_target(&self.left_proof, &self.dummy_proof)?;
        pw.set_proof_with_pis_target(&self.right_proof, &self.dummy_proof)?;
        pw.set_verifier_data_target(&self.verifier_data_target, &self.circuit_data.verifier_only)?;

        let proof = self.circuit_data.prove(pw)?;
        let stmt = Statement::try_from_fields(&proof.public_inputs)?;
        Ok((stmt, proof))
    }

    fn prove_merge(
        &self,
        left_stmt: &Statement,
        left_proof: &Self::Proof,
        right_stmt: &Statement,
        right_proof: &Self::Proof,
    ) -> Result<(Statement, Self::Proof)> {
        let expected_pis = self.circuit_data.common.num_public_inputs;
        ensure!(
            left_proof.public_inputs.len() == expected_pis,
            "left proof public inputs length {} != expected {expected_pis}",
            left_proof.public_inputs.len()
        );
        ensure!(
            right_proof.public_inputs.len() == expected_pis,
            "right proof public inputs length {} != expected {expected_pis}",
            right_proof.public_inputs.len()
        );
        ensure!(
            Statement::try_from_fields(&left_proof.public_inputs)? == *left_stmt,
            "left proof public inputs do not match left_stmt"
        );
        ensure!(
            Statement::try_from_fields(&right_proof.public_inputs)? == *right_stmt,
            "right proof public inputs do not match right_stmt"
        );
        let expected_stmt = left_stmt
            .checked_combine(*right_stmt)
            .ok_or_else(|| anyhow!("merged statement count overflow"))?;
        ensure!(
            expected_stmt.count < MAX_COUNT,
            "merged count {} exceeds 2^48 bound",
            expected_stmt.count
        );

        let mut pw = PartialWitness::new();
        pw.set_bool_target(self.is_merge, true)?;
        for t in self.leaf_elem {
            pw.set_target(t, F::ZERO)?;
        }
        pw.set_proof_with_pis_target(&self.left_proof, left_proof)?;
        pw.set_proof_with_pis_target(&self.right_proof, right_proof)?;
        pw.set_verifier_data_target(&self.verifier_data_target, &self.circuit_data.verifier_only)?;

        let proof = self.circuit_data.prove(pw)?;
        let stmt = Statement::try_from_fields(&proof.public_inputs)?;
        ensure!(stmt == expected_stmt, "merged proof statement mismatch");
        Ok((stmt, proof))
    }

    fn verify(&self, stmt: &Statement, proof: &Self::Proof) -> Result<()> {
        let expected_pis = self.circuit_data.common.num_public_inputs;
        ensure!(
            proof.public_inputs.len() == expected_pis,
            "proof public inputs length {} != expected {expected_pis}",
            proof.public_inputs.len()
        );
        ensure!(
            Statement::try_from_fields(&proof.public_inputs)? == *stmt,
            "proof public inputs do not match claimed statement"
        );
        ensure!(stmt.count >= 1, "proof must represent non-empty range");
        ensure!(
            stmt.count < MAX_COUNT,
            "proof count {} exceeds 2^48 bound",
            stmt.count
        );
        check_cyclic_proof_verifier_data(
            proof,
            &self.circuit_data.verifier_only,
            &self.circuit_data.common,
        )?;
        self.circuit_data.verify(proof.clone())
    }
}
