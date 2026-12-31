// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* ElementMatrixHexQuad.h                                      (C) 2000-2026 */
/*                                                                           */
/* Contains functions to compute the FEM element matrices for Soildynamics   */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the element matrix for a quadrilateral element (QUAD4, ℙ1 FE).
 *
 * Theory:
 *   a(𝐮,𝐯) = ∫∫ [(∂²𝐮/∂𝑡²).(𝐯)]dΩ + ∫∫ [σ(𝐮):ε(𝐯)]dΩ
 *
 *   with  trial func 𝐮 = (𝑢𝑥,𝑢𝑦) and test func 𝐯 = (𝑣𝑥,𝑣𝑦),
 *   σ(𝐮) is stress tensor with     σᵢⱼ = λδᵢⱼεₖₖ + 2μεᵢⱼ
 *   ε(𝐯) is strain tensor with     εᵢⱼ = 0.5 (∂𝑣ᵢ/∂xⱼ + ∂𝑣ⱼ/∂xᵢ)
 *
 *   the bilinear integral after Newmark-Beta and damping terms expands to:
 *
 *      a(𝐮,𝐯) =   ∫∫ (c₀)(𝐮.𝐯)
 *               + ∫∫ (c₁)(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ (c₁+2c₂)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ (c₂)(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
 *
 *   with c₀ = (ρ)/(β δ𝑡²) + (ηₘ ρ γ)/(β δ𝑡)
 *        c₁ = λ + (λ ηₖ γ)/(β δ𝑡)
 *        c₂ = 2μ + (2μ ηₖ γ)/(β δ𝑡)
 *
 *
 * Steps involved:
 * 1. Define Gauss points (2x2) and weights.
 * 2. Loop over Gauss points to compute the gradients in physical space
 *    and the determinant of the Jacobian, via computeGradientsAndJacobianQuad4.
 * 3. Compute the integration weight.
 * 4. Assemble the element matrix using the computed gradients.
 *
 * @param cell The cell for which the element matrix is computed.
 * @return The computed element matrix.
 */
/*---------------------------------------------------------------------------*/

static ARCCORE_HOST_DEVICE inline void
computeElementMatrixQuad4Base(
const RealVector<4>& dxu, const RealVector<4>& dyu, const RealVector<4>& N,
Real integration_weight, Real c0, Real c1, Real c2, RealMatrix<8, 8>& element_matrix)
{
  // Displacement gradient vectors in nodal order [u1x, u1y, ..., u4x, u4y]
  const RealVector<8> dxUx = { { dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3), 0. } };
  const RealVector<8> dyUx = { { dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3), 0. } };
  const RealVector<8> dxUy = { { 0., dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3) } };
  const RealVector<8> dyUy = { { 0., dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3) } };

  // Shape function vectors for x and y components
  const RealVector<8> Nx = { { N(0), 0., N(1), 0., N(2), 0., N(3), 0. } };
  const RealVector<8> Ny = { { 0., N(0), 0., N(1), 0., N(2), 0., N(3) } };

  const RealVector<8> shear_gradient = dyUx + dxUy;

  for (Int32 row = 0; row < 8; ++row) {
    for (Int32 col = 0; col < 8; ++col) {
      // ∫∫ (c₀)(𝐮.𝐯)
      const Real mass = c0 * (Nx(row) * Nx(col) + Ny(row) * Ny(col)) * integration_weight;

      // ∫∫ (c₁+2c₂)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
      const Real normal_strain_energy = (c1 + 2. * c2) *
      (dxUx(row) * dxUx(col) + dyUy(row) * dyUy(col)) * integration_weight;

      // ∫∫ (c₁)(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
      const Real compressibility_effect = c1 *
      (dyUy(row) * dxUx(col) + dxUx(row) * dyUy(col)) * integration_weight;

      // ∫∫ (c₂)(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
      const Real shear_energy = c2 * shear_gradient(row) * shear_gradient(col) * integration_weight;

      element_matrix(row, col) += mass + normal_strain_energy + compressibility_effect + shear_energy;
    }
  }
}

ARCCORE_HOST_DEVICE RealMatrix<8, 8>
computeElementMatrixQuad4Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const ax::VariableNodeReal3InView& coordinates,
                            Real c0, Real c1, Real c2)
{
  // The weights of the 2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<8, 8> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad4Gpu(cell_lid, cell_node, coordinates, xi, eta);
      const auto N = FemUtils::ShapeFunctions::computeShapeFunctionsQuad4(xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      computeElementMatrixQuad4Base(gp_info.dN_dx, gp_info.dN_dy, N, integration_weight, c0, c1, c2, element_matrix);
    }
  }

  return element_matrix;
}

ARCCORE_HOST_DEVICE RealMatrix<2, 8>
computeElementVectorQuad4Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const ax::VariableNodeReal3InView& coordinates,
                            Real c0, Real c1, Real c2, Int32 row_node)
{
  // The weights of the 2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  const Int32 row_x = 2 * row_node;
  const Int32 row_y = row_x + 1;
  RealMatrix<2, 8> element_rows;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad4Gpu(cell_lid, cell_node, coordinates, xi, eta);
      const auto N = FemUtils::ShapeFunctions::computeShapeFunctionsQuad4(xi, eta);
      const auto& dxu = gp_info.dN_dx;
      const auto& dyu = gp_info.dN_dy;
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;

      // Displacement gradient vectors in nodal order [u₁ₓ, u₁ᵧ, ..., u₄ₓ, u₄ᵧ].
      const RealVector<8> dxUx = { { dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3), 0. } };
      const RealVector<8> dyUx = { { dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3), 0. } };
      const RealVector<8> dxUy = { { 0., dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3) } };
      const RealVector<8> dyUy = { { 0., dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3) } };

      const RealVector<8> Nx = { { N(0), 0., N(1), 0., N(2), 0., N(3), 0. } };
      const RealVector<8> Ny = { { 0., N(0), 0., N(1), 0., N(2), 0., N(3) } };

      // (c₀)(𝐮.𝐯)
      const RealVector<8> mass_x = c0 * (Nx(row_x) * Nx + Ny(row_x) * Ny) * integration_weight;
      const RealVector<8> mass_y = c0 * (Nx(row_y) * Nx + Ny(row_y) * Ny) * integration_weight;

      // (c₁+2c₂)(∂𝑣𝑥/∂𝑥 ∂𝑢𝑥/∂𝑥 + ∂𝑣𝑦/∂𝑦 ∂𝑢𝑦/∂𝑦)
      const RealVector<8> normal_strain_energy_x = (c1 + 2. * c2) * (dxUx(row_x) * dxUx + dyUy(row_x) * dyUy) * integration_weight;
      const RealVector<8> normal_strain_energy_y = (c1 + 2. * c2) * (dxUx(row_y) * dxUx + dyUy(row_y) * dyUy) * integration_weight;

      // (c₁)(∂𝑣𝑥/∂𝑥 ∂𝑢𝑦/∂𝑦 + ∂𝑣𝑦/∂𝑦 ∂𝑢𝑥/∂𝑥)
      const RealVector<8> compressibility_effect_x = c1 * (dxUx(row_x) * dyUy + dyUy(row_x) * dxUx) * integration_weight;
      const RealVector<8> compressibility_effect_y = c1 * (dxUx(row_y) * dyUy + dyUy(row_y) * dxUx) * integration_weight;

      // (c₂)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)(∂𝑢𝑥/∂𝑦 + ∂𝑢𝑦/∂𝑥)
      const RealVector<8> shear_gradient = dyUx + dxUy;
      const RealVector<8> shear_energy_x = c2 * (shear_gradient(row_x) * shear_gradient) * integration_weight;
      const RealVector<8> shear_energy_y = c2 * (shear_gradient(row_y) * shear_gradient) * integration_weight;

      const RealVector<8> result_x = mass_x + normal_strain_energy_x + compressibility_effect_x + shear_energy_x;
      const RealVector<8> result_y = mass_y + normal_strain_energy_y + compressibility_effect_y + shear_energy_y;
      element_rows += RealMatrix<2, 8>(result_x, result_y);
    }
  }

  return element_rows;
}

RealMatrix<8, 8> FemModuleSoildynamics::
_computeElementMatrixQuad4(Cell cell)
{
  // The weights of the 2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<8, 8> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = ArcaneFemFunctions::FeOperation2D::computeGradientsAndJacobianQuad4(cell, m_node_coord, xi, eta);
      const auto N = Arcane::FemUtils::ShapeFunctions::computeShapeFunctionsQuad4(xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      computeElementMatrixQuad4Base(gp_info.dN_dx, gp_info.dN_dy, N, integration_weight, c0, c1, c2, element_matrix);
    }
  }

  return element_matrix;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the element matrix for a hexahedral element (HEXA8, ℙ1 FE).
 *
 * Theory:
 *
 *   a(𝐮,𝐯) = ∫∫∫ [(∂²𝐮/∂𝑡²).(𝐯)] dΩ + ∫∫∫ [σ(𝐮):ε(𝐯)] dΩ
 *
 *   with trial function 𝐮 = (𝑢𝑥, 𝑢𝑦, 𝑢𝑧) and test function 𝐯 = (𝑣𝑥, 𝑣𝑦, 𝑣𝑧),
 *   σ(𝐮) is the stress tensor, given by     σᵢⱼ = λδᵢⱼεₖₖ + 2μεᵢⱼ
 *   ε(𝐯) is the strain tensor, defined as    εᵢⱼ = 0.5 (∂𝑣ᵢ/∂xⱼ + ∂𝑣ⱼ/∂xᵢ)
 *
 *   The bilinear integral after applying the Newmark-Beta scheme and damping terms expands to:
 *
 *      a(𝐮,𝐯) =   ∫∫∫ (c₀)(𝐮⋅𝐯)
 *               + ∫∫∫ (c₁) (∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑧/∂𝑧 +
 *                           ∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦 +
 *                           ∂𝑢𝑧/∂𝑧 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑧/∂𝑧 +
 *                           ∂𝑢𝑦/∂𝑦 ∂𝑣𝑧/∂𝑧 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑦/∂𝑦 )
 *               + ∫∫∫ (c₂)(2(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑧/∂𝑧) +
 *                           (∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥) +
 *                           (∂𝑢𝑧/∂𝑦 + ∂𝑢𝑦/∂𝑧)(∂𝑣𝑦/∂𝑧 + ∂𝑣𝑧/∂𝑦) +
 *                           (∂𝑢𝑥/∂𝑧 + ∂𝑢𝑧/∂𝑥)(∂𝑣𝑧/∂𝑥 + ∂𝑣𝑥/∂𝑧) )
 *
 *   with c₀ = (ρ)/(β δ𝑡²) + (ηₘ ρ γ)/(β δ𝑡)
 *        c₁ = λ + (λ ηₖ γ)/(β δ𝑡)
 *        c₂ = 2μ + (2μ ηₖ γ)/(β δ𝑡)
 *
 * Steps involved:
 * 1. Define Gauss points (2x2x2) and weights.
 * 2. Loop over Gauss points to compute the gradients in physical space
 *    and the determinant of the Jacobian, via computeGradientsAndJacobianHexa8
 * 3. Compute the integration weight.
 * 4. Assemble the element matrix using the computed gradients.
 *
 * @param cell The cell for which the element matrix is computed.
 * @return The computed element matrix.
 */
/*---------------------------------------------------------------------------*/

static ARCCORE_HOST_DEVICE inline void
computeElementMatrixHexa8Base(
const RealVector<8>& dxu, const RealVector<8>& dyu, const RealVector<8>& dzu, const RealVector<8>& N,
Real integration_weight, Real c0, Real c1, Real c2, RealMatrix<24, 24>& element_matrix)
{
  // Displacement gradient vectors in nodal order [u1x, u1y, u1z, ..., u8x, u8y, u8z]

  // X-displacement gradients
  const RealVector<24> dxUx = { { dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3), 0., 0.,
                                  dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7), 0., 0. } };
  const RealVector<24> dyUx = { { dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3), 0., 0.,
                                  dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7), 0., 0. } };
  const RealVector<24> dzUx = { { dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3), 0., 0.,
                                  dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7), 0., 0. } };

  // Y-displacement gradients
  const RealVector<24> dxUy = { { 0., dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3), 0.,
                                  0., dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7), 0. } };
  const RealVector<24> dyUy = { { 0., dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3), 0.,
                                  0., dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7), 0. } };
  const RealVector<24> dzUy = { { 0., dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3), 0.,
                                  0., dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7), 0. } };

  // Z-displacement gradients
  const RealVector<24> dxUz = { { 0., 0., dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3),
                                  0., 0., dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7) } };
  const RealVector<24> dyUz = { { 0., 0., dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3),
                                  0., 0., dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7) } };
  const RealVector<24> dzUz = { { 0., 0., dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3),
                                  0., 0., dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7) } };

  // Shape function vectors for x, y, z components
  const RealVector<24> Nx = { { N(0), 0., 0., N(1), 0., 0., N(2), 0., 0., N(3), 0., 0.,
                                N(4), 0., 0., N(5), 0., 0., N(6), 0., 0., N(7), 0., 0. } };
  const RealVector<24> Ny = { { 0., N(0), 0., 0., N(1), 0., 0., N(2), 0., 0., N(3), 0.,
                                0., N(4), 0., 0., N(5), 0., 0., N(6), 0., 0., N(7), 0. } };
  const RealVector<24> Nz = { { 0., 0., N(0), 0., 0., N(1), 0., 0., N(2), 0., 0., N(3),
                                0., 0., N(4), 0., 0., N(5), 0., 0., N(6), 0., 0., N(7) } };

  const RealVector<24> shear_gradient_xy = dyUx + dxUy;
  const RealVector<24> shear_gradient_xz = dzUx + dxUz;
  const RealVector<24> shear_gradient_yz = dzUy + dyUz;

  for (Int32 row = 0; row < 24; ++row) {
    for (Int32 col = 0; col < 24; ++col) {
      // ∫∫∫ (c₀)(𝐮⋅𝐯)
      const Real mass = c0 *
      (Nx(row) * Nx(col) + Ny(row) * Ny(col) + Nz(row) * Nz(col)) * integration_weight;

      // ∫∫∫ (c₁+2c₂)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑧/∂𝑧)
      const Real normal_strain_energy = (c1 + 2. * c2) *
      (dxUx(row) * dxUx(col) + dyUy(row) * dyUy(col) + dzUz(row) * dzUz(col)) * integration_weight;

      // ∫∫∫ (c₁)(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦
      //        + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑧/∂𝑧
      //        + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑧/∂𝑧 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑦/∂𝑦)
      const Real compressibility_effect = c1 *
      (dxUx(row) * (dyUy(col) + dzUz(col)) +
       dyUy(row) * (dxUx(col) + dzUz(col)) +
       dzUz(row) * (dxUx(col) + dyUy(col))) * integration_weight;

      // ∫∫∫ (c₂)(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
      //   + (c₂)(∂𝑢𝑧/∂𝑦 + ∂𝑢𝑦/∂𝑧)(∂𝑣𝑦/∂𝑧 + ∂𝑣𝑧/∂𝑦)
      //   + (c₂)(∂𝑢𝑥/∂𝑧 + ∂𝑢𝑧/∂𝑥)(∂𝑣𝑧/∂𝑥 + ∂𝑣𝑥/∂𝑧)
      const Real shear_energy = c2 *
      (shear_gradient_xy(row) * shear_gradient_xy(col) +
       shear_gradient_xz(row) * shear_gradient_xz(col) +
       shear_gradient_yz(row) * shear_gradient_yz(col)) * integration_weight;

      element_matrix(row, col) += mass + normal_strain_energy + compressibility_effect + shear_energy;
    }
  }
}

ARCCORE_HOST_DEVICE RealMatrix<24, 24>
computeElementMatrixHexa8Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const ax::VariableNodeReal3InView& coordinates,
                            Real c0, Real c1, Real c2)
{
  // The weights of the 2x2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<24, 24> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      for (const auto& [zeta, weight_zeta] : gauss_points) {
        const auto gp_info = FemUtils::Gpu::FeOperation3D::computeGradientsAndJacobianHexa8Gpu(cell_lid, cell_node, coordinates, xi, eta, zeta);
        const auto N = FemUtils::ShapeFunctions::computeShapeFunctionsHexa8(xi, eta, zeta);
        const Real integration_weight = weight_xi * weight_eta * weight_zeta * gp_info.det_j;
        computeElementMatrixHexa8Base(gp_info.dN_dx, gp_info.dN_dy, gp_info.dN_dz, N, integration_weight, c0, c1, c2, element_matrix);
      }
    }
  }

  return element_matrix;
}

ARCCORE_HOST_DEVICE RealMatrix<3, 24>
computeElementVectorHexa8Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const ax::VariableNodeReal3InView& coordinates,
                            Real c0, Real c1, Real c2, Int32 row_node)
{
  // The weights of the 2x2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<3, 24> element_rows;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      for (const auto& [zeta, weight_zeta] : gauss_points) {
        const auto gp_info = FemUtils::Gpu::FeOperation3D::computeGradientsAndJacobianHexa8Gpu(cell_lid, cell_node, coordinates, xi, eta, zeta);
        const auto N = FemUtils::ShapeFunctions::computeShapeFunctionsHexa8(xi, eta, zeta);
        const auto& dxu = gp_info.dN_dx;
        const auto& dyu = gp_info.dN_dy;
        const auto& dzu = gp_info.dN_dz;
        const Real integration_weight = weight_xi * weight_eta * weight_zeta * gp_info.det_j;

        // Test function value and derivatives at the row node.
        const Real n = N(row_node);
        const Real dx = dxu(row_node);
        const Real dy = dyu(row_node);
        const Real dz = dzu(row_node);

        // Trial displacement gradient vectors in nodal order [u₁𝑥, u₁𝑦, u₁𝑧, ..., u₈𝑥, u₈𝑦, u₈𝑧].
        const RealVector<24> dxUx = { { dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3), 0., 0.,
                                        dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7), 0., 0. } };
        const RealVector<24> dyUx = { { dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3), 0., 0.,
                                        dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7), 0., 0. } };
        const RealVector<24> dzUx = { { dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3), 0., 0.,
                                        dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7), 0., 0. } };

        const RealVector<24> dxUy = { { 0., dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3), 0.,
                                        0., dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7), 0. } };
        const RealVector<24> dyUy = { { 0., dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3), 0.,
                                        0., dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7), 0. } };
        const RealVector<24> dzUy = { { 0., dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3), 0.,
                                        0., dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7), 0. } };

        const RealVector<24> dxUz = { { 0., 0., dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3),
                                        0., 0., dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7) } };
        const RealVector<24> dyUz = { { 0., 0., dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3),
                                        0., 0., dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7) } };
        const RealVector<24> dzUz = { { 0., 0., dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3),
                                        0., 0., dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7) } };

        const RealVector<24> Nx = { { N(0), 0., 0., N(1), 0., 0., N(2), 0., 0., N(3), 0., 0.,
                                      N(4), 0., 0., N(5), 0., 0., N(6), 0., 0., N(7), 0., 0. } };
        const RealVector<24> Ny = { { 0., N(0), 0., 0., N(1), 0., 0., N(2), 0., 0., N(3), 0.,
                                      0., N(4), 0., 0., N(5), 0., 0., N(6), 0., 0., N(7), 0. } };
        const RealVector<24> Nz = { { 0., 0., N(0), 0., 0., N(1), 0., 0., N(2), 0., 0., N(3),
                                      0., 0., N(4), 0., 0., N(5), 0., 0., N(6), 0., 0., N(7) } };

        // (c₀)(𝐮⋅𝐯)
        const RealVector<24> mass_x = (c0 * n) * Nx;
        const RealVector<24> mass_y = (c0 * n) * Ny;
        const RealVector<24> mass_z = (c0 * n) * Nz;

        // (c₁+2c₂)(∂𝑣𝑥/∂𝑥 ∂𝑢𝑥/∂𝑥 + ∂𝑣𝑦/∂𝑦 ∂𝑢𝑦/∂𝑦 + ∂𝑣𝑧/∂𝑧 ∂𝑢𝑧/∂𝑧)
        const RealVector<24> normal_strain_energy_x = ((c1 + 2. * c2) * dx) * dxUx;
        const RealVector<24> normal_strain_energy_y = ((c1 + 2. * c2) * dy) * dyUy;
        const RealVector<24> normal_strain_energy_z = ((c1 + 2. * c2) * dz) * dzUz;

        // c₁[∂𝑣𝑥/∂𝑥 (∂𝑢𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧) + ∂𝑣𝑦/∂𝑦 (∂𝑢𝑥/∂𝑥 + ∂𝑢𝑧/∂𝑧) + ∂𝑣𝑧/∂𝑧 (∂𝑢𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦)]
        const RealVector<24> compressibility_effect_x = (c1 * dx) * (dyUy + dzUz);
        const RealVector<24> compressibility_effect_y = (c1 * dy) * (dxUx + dzUz);
        const RealVector<24> compressibility_effect_z = (c1 * dz) * (dxUx + dyUy);

        // c₂[(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)(∂𝑢𝑥/∂𝑦 + ∂𝑢𝑦/∂𝑥) + (∂𝑣𝑥/∂𝑧 + ∂𝑣𝑧/∂𝑥)(∂𝑢𝑥/∂𝑧 + ∂𝑢𝑧/∂𝑥) + (∂𝑣𝑦/∂𝑧 + ∂𝑣𝑧/∂𝑦)(∂𝑢𝑦/∂𝑧 + ∂𝑢𝑧/∂𝑦)]
        const RealVector<24> shear_gradient_xy = dyUx + dxUy;
        const RealVector<24> shear_gradient_xz = dzUx + dxUz;
        const RealVector<24> shear_gradient_yz = dzUy + dyUz;
        const RealVector<24> shear_energy_x = c2 * (dy * shear_gradient_xy + dz * shear_gradient_xz);
        const RealVector<24> shear_energy_y = c2 * (dx * shear_gradient_xy + dz * shear_gradient_yz);
        const RealVector<24> shear_energy_z = c2 * (dx * shear_gradient_xz + dy * shear_gradient_yz);

        const RealVector<24> result_x = (mass_x + normal_strain_energy_x + compressibility_effect_x + shear_energy_x) * integration_weight;
        const RealVector<24> result_y = (mass_y + normal_strain_energy_y + compressibility_effect_y + shear_energy_y) * integration_weight;
        const RealVector<24> result_z = (mass_z + normal_strain_energy_z + compressibility_effect_z + shear_energy_z) * integration_weight;
        element_rows += RealMatrix<3, 24>(result_x, result_y, result_z);
      }
    }
  }

  return element_rows;
}

RealMatrix<24, 24> FemModuleSoildynamics::
_computeElementMatrixHexa8(Cell cell)
{
  // The weights of the 2x2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<24, 24> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      for (const auto& [zeta, weight_zeta] : gauss_points) {
        const auto gp_info = ArcaneFemFunctions::FeOperation3D::computeGradientsAndJacobianHexa8(cell, m_node_coord, xi, eta, zeta);
        const auto N = Arcane::FemUtils::ShapeFunctions::computeShapeFunctionsHexa8(xi, eta, zeta);
        const Real integration_weight = weight_xi * weight_eta * weight_zeta * gp_info.det_j;
        computeElementMatrixHexa8Base(gp_info.dN_dx, gp_info.dN_dy, gp_info.dN_dz, N, integration_weight, c0, c1, c2, element_matrix);
      }
    }
  }

  return element_matrix;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes 3D paraxial element matrix for a quadrangular element (ℙ1 FE).
 *
 * Theory:
 *
 *   a(𝐮,𝐯) =  ∫∫ (cₚ 𝑁𝑥² + cₛ (1 - 𝑁𝑥²))(𝑢𝑥 𝑣𝑥) +
 *             ∫∫ (cₚ 𝑁𝑦² + cₛ (1 - 𝑁𝑦²))(𝑢𝑦 𝑣𝑦) +
 *             ∫∫ (cₚ 𝑁𝑧² + cₛ (1 - 𝑁𝑧²))(𝑢𝑧 𝑣𝑧) +
 *             ∫∫ (𝑁𝑥 𝑁𝑦 (cₚ - cₛ))(𝑢𝑥 𝑣𝑦) + ∫∫ (c₇)(𝑁𝑥 𝑁𝑧 (cₚ - cₛ))(𝑢𝑥 𝑣𝑧) +
 *             ∫∫ (𝑁𝑦 𝑁𝑥 (cₚ - cₛ))(𝑢𝑦 𝑣𝑥) + ∫∫ (c₇)(𝑁𝑦 𝑁𝑧 (cₚ - cₛ))(𝑢𝑦 𝑣𝑧) +
 *             ∫∫ (𝑁𝑧 𝑁𝑥 (cₚ - cₛ))(𝑢𝑧 𝑣𝑥) + ∫∫ (c₇)(𝑁𝑧 𝑁𝑦 (cₚ - cₛ))(𝑢𝑧 𝑣𝑦) ;
 *
 *   with trial function 𝐮 = (𝑢𝑥, 𝑢𝑦, 𝑢𝑧) and test function 𝐯 = (𝑣𝑥, 𝑣𝑦, 𝑣𝑧)
 */
/*---------------------------------------------------------------------------*/

static ARCCORE_HOST_DEVICE inline RealMatrix<12, 12>
computeParaxialElementMatrixQuad4Base(Real3 N, Real cp, Real cs)
{
  RealVector<12> Ux = {{ 1., 0., 0., 1., 0., 0., 1., 0., 0., 1., 0., 0. }};
  RealVector<12> Uy = {{ 0., 1., 0., 0., 1., 0., 0., 1., 0., 0., 1., 0. }};
  RealVector<12> Uz = {{ 0., 0., 1., 0., 0., 1., 0., 0., 1., 0., 0., 1. }};

  RealMatrix<12, 12> int_Omega_i = (((N.x * N.x * cp + (1. - N.x * N.x) * cs)) * (massMatrix(Ux, Ux)) +
                                    ((N.y * N.y * cp + (1. - N.y * N.y) * cs)) * (massMatrix(Uy, Uy)) +
                                    ((N.z * N.z * cp + (1. - N.z * N.z) * cs)) * (massMatrix(Uz, Uz)) +
                                    ((N.x * N.y * (cp - cs))) * (massMatrix(Ux, Uy)) +
                                    ((N.x * N.z * (cp - cs))) * (massMatrix(Ux, Uz)) +
                                    ((N.y * N.x * (cp - cs))) * (massMatrix(Uy, Ux)) +
                                    ((N.y * N.z * (cp - cs))) * (massMatrix(Uy, Uz)) +
                                    ((N.z * N.x * (cp - cs))) * (massMatrix(Uz, Ux)) +
                                    ((N.z * N.y * (cp - cs))) * (massMatrix(Uz, Uy))) / 20.;
  return int_Omega_i;
}

static ARCCORE_HOST_DEVICE inline RealMatrix<12, 12>
computeParaxialElementMatrixQuad4Gpu(FaceLocalId face, const IndexedFaceNodeConnectivityView& face_node,
                                    const ax::VariableNodeReal3InView& coordinates, Real cp, Real cs)
{
  const Real3 normal = FemUtils::Gpu::MeshOperation::computeNormalQuad(face, face_node, coordinates);
  return computeParaxialElementMatrixQuad4Base(normal, cp, cs);
}

RealMatrix<12, 12> FemModuleSoildynamics::
_computeParaxialElementMatrixQuad4(Face face)
{
  const Real3 normal = ArcaneFemFunctions::MeshOperation::computeNormalQuad(face, m_node_coord);
  return computeParaxialElementMatrixQuad4Base(normal, cp, cs);
}