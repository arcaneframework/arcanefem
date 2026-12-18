// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* ElementMatrixHexQuad.h                                      (C) 2000-2026 */
/*                                                                           */
/* Contains functions to compute the FEM element matrices for Elasticity     */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the element matrix for a quadrilateral element (QUAD4, ℙ1 FE).
 *
 * Theory:
 *
 *   a(𝐮,𝐯) = ∫∫ σ(𝐮):ε(𝐯)dΩ     with  𝐮 = (𝑢𝑥,𝑢𝑦) and 𝐯 = (𝑣𝑥,𝑣𝑦)
 *   σ(𝐮) is stress tensor       with  σᵢⱼ = λδᵢⱼεₖₖ + 2μεᵢⱼ
 *   ε(𝐯) is strain tensor       with  εᵢⱼ = 0.5 (∂𝑣ᵢ/∂xⱼ + ∂𝑣ⱼ/∂xᵢ)
 *
 *   the bilinear integral expands to
 *
 *      a(𝐮,𝐯) = ∫∫ [σ_𝑥𝑥ε_𝑥𝑥 + σ_𝑦𝑦ε_𝑦𝑦 + 2σ_𝑥𝑦ε_𝑥𝑦]dΩ
 *
 *   this further expands to
 *
 *      a(𝐮,𝐯) =   ∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
 *
 *   - The first term is "normal strain energy"
 *   - The second term is "compressibility effect"
 *   - The third term is "shear energy"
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

ARCCORE_HOST_DEVICE RealMatrix<8, 8> computeElementMatrixQuad4Base(
const RealVector<4>& dxu, const RealVector<4>& dyu, Real integration_weight, Real lambda, Real mu)
{
  // Create displacement gradient vectors for x and y components
  // For quad4: 4 nodes × 2 DOF = 8 total DOF
  // Pattern: [u1x, u1y, u2x, u2y, u3x, u3y, u4x, u4y]
  RealVector<8> dxUx = {{ dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3), 0. }};
  RealVector<8> dyUx = {{ dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3), 0. }};
  RealVector<8> dxUy = {{ 0., dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3) }};
  RealVector<8> dyUy = {{ 0., dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3) }};

  // ∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
  RealMatrix<8, 8> normal_strain_energy = (lambda + 2 * mu) * ((dxUx ^ dxUx) + (dyUy ^ dyUy)) * integration_weight;

  // ∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
  RealMatrix<8, 8> compressibility_effect = (lambda) * ((dyUy ^ dxUx) + (dxUx ^ dyUy)) * integration_weight;

  // ∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
  RealMatrix<8, 8> shear_energy = (mu) * ((dxUy + dyUx) ^ (dyUx + dxUy)) * integration_weight;

  return (normal_strain_energy + compressibility_effect + shear_energy);
}

ARCCORE_HOST_DEVICE RealMatrix<8, 8>
computeElementMatrixQuad4Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cn_cv,
                            const Accelerator::VariableNodeReal3InView& in_node_coord,
                            Real lambda, Real mu)
{
  // The weights of the 2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<8, 8> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = Arcane::FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad4Gpu(cell_lid, cn_cv, in_node_coord, xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      element_matrix += computeElementMatrixQuad4Base(gp_info.dN_dx, gp_info.dN_dy, integration_weight, lambda, mu);
    }
  }

  return element_matrix;
}

ARCCORE_HOST_DEVICE RealMatrix<2, 8>
computeElementVectorQuad4Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cn_cv,
                            const Accelerator::VariableNodeReal3InView& in_node_coord,
                            Real lambda, Real mu, Int32 row_node)
{
  // The weights of the 2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  const Int32 row_x = 2 * row_node;
  const Int32 row_y = row_x + 1;
  RealMatrix<2, 8> element_rows;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = Arcane::FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad4Gpu(cell_lid, cn_cv, in_node_coord, xi, eta);
      const auto& dxu = gp_info.dN_dx;
      const auto& dyu = gp_info.dN_dy;
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;

      // Displacement gradient vectors in nodal order [u₁ₓ, u₁ᵧ, ..., u₄ₓ, u₄ᵧ].
      const RealVector<8> dxUx = { { dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3), 0. } };
      const RealVector<8> dyUx = { { dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3), 0. } };
      const RealVector<8> dxUy = { { 0., dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3) } };
      const RealVector<8> dyUy = { { 0., dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3) } };

      // (λ+2μ)(∂𝑣𝑥/∂𝑥 ∂𝑢𝑥/∂𝑥 + ∂𝑣𝑦/∂𝑦 ∂𝑢𝑦/∂𝑦)
      const RealVector<8> normal_strain_energy_x = (lambda + 2 * mu) * (dxUx(row_x) * dxUx + dyUy(row_x) * dyUy) * integration_weight;
      const RealVector<8> normal_strain_energy_y = (lambda + 2 * mu) * (dxUx(row_y) * dxUx + dyUy(row_y) * dyUy) * integration_weight;

      // λ(∂𝑣𝑥/∂𝑥 ∂𝑢𝑦/∂𝑦 + ∂𝑣𝑦/∂𝑦 ∂𝑢𝑥/∂𝑥)
      const RealVector<8> compressibility_effect_x = lambda * (dxUx(row_x) * dyUy + dyUy(row_x) * dxUx) * integration_weight;
      const RealVector<8> compressibility_effect_y = lambda * (dxUx(row_y) * dyUy + dyUy(row_y) * dxUx) * integration_weight;

      // μ(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)(∂𝑢𝑥/∂𝑦 + ∂𝑢𝑦/∂𝑥)
      const RealVector<8> shear_gradient = dyUx + dxUy;
      const RealVector<8> shear_energy_x = mu * (shear_gradient(row_x) * shear_gradient) * integration_weight;
      const RealVector<8> shear_energy_y = mu * (shear_gradient(row_y) * shear_gradient) * integration_weight;

      const RealVector<8> result_x = normal_strain_energy_x + compressibility_effect_x + shear_energy_x;
      const RealVector<8> result_y = normal_strain_energy_y + compressibility_effect_y + shear_energy_y;
      element_rows += RealMatrix<2, 8>(result_x, result_y);
    }
  }

  return element_rows;
}

RealMatrix<8, 8> FemModuleElasticity::_computeElementMatrixQuad4(Cell cell)
{
  // The weights of the 2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<8, 8> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = ArcaneFemFunctions::FeOperation2D::computeGradientsAndJacobianQuad4(cell, m_node_coord, xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      element_matrix += computeElementMatrixQuad4Base(gp_info.dN_dx, gp_info.dN_dy, integration_weight, lambda, mu);
    }
  }

  return element_matrix;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the element matrix for a quadrilateral element (QUAD8, ℙ2 FE).
 *
 * Theory:
 *
 *   a(𝐮,𝐯) = ∫∫ σ(𝐮):ε(𝐯)dΩ     with  𝐮 = (𝑢𝑥,𝑢𝑦) and 𝐯 = (𝑣𝑥,𝑣𝑦)
 *   σ(𝐮) is stress tensor       with  σᵢⱼ = λδᵢⱼεₖₖ + 2μεᵢⱼ
 *   ε(𝐯) is strain tensor       with  εᵢⱼ = 0.5 (∂𝑣ᵢ/∂xⱼ + ∂𝑣ⱼ/∂xᵢ)
 *
 *   the bilinear integral expands to
 *
 *      a(𝐮,𝐯) = ∫∫ [σ_𝑥𝑥ε_𝑥𝑥 + σ_𝑦𝑦ε_𝑦𝑦 + 2σ_𝑥𝑦ε_𝑥𝑦]dΩ
 *
 *   this further expands to
 *
 *      a(𝐮,𝐯) =   ∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
 *
 *   - The first term is "normal strain energy"
 *   - The second term is "compressibility effect"
 *   - The third term is "shear energy"
 *
 * Steps involved:
 * 1. Define Gauss points (3x3) and weights.
 * 2. Loop over Gauss points to compute the gradients in physical space
 *    and the determinant of the Jacobian, via computeGradientsAndJacobianQuad8.
 * 3. Compute the integration weight.
 * 4. Assemble the element matrix using the computed gradients.
 *
 * @param cell The cell for which the element matrix is computed.
 * @return The computed element matrix.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE RealMatrix<16, 16> computeElementMatrixQuad8Base(
const RealVector<8>& dxu, const RealVector<8>& dyu, Real integration_weight, Real lambda, Real mu)
{
  // Create displacement gradient vectors for x and y components
  // For quad8: 8 nodes × 2 DOF = 16 total DOF
  // Pattern: [u1x, u1y, u2x, u2y, ..., u8x, u8y]
  RealVector<16> dxUx = {{ dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3), 0.,
                            dxu(4), 0., dxu(5), 0., dxu(6), 0., dxu(7), 0. }};
  RealVector<16> dyUx = {{ dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3), 0.,
                            dyu(4), 0., dyu(5), 0., dyu(6), 0., dyu(7), 0. }};
  RealVector<16> dxUy = {{ 0., dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3),
                            0., dxu(4), 0., dxu(5), 0., dxu(6), 0., dxu(7) }};
  RealVector<16> dyUy = {{ 0., dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3),
                            0., dyu(4), 0., dyu(5), 0., dyu(6), 0., dyu(7) }};

  // ∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
  RealMatrix<16, 16> normal_strain_energy = (lambda + 2 * mu) * ((dxUx ^ dxUx) + (dyUy ^ dyUy)) * integration_weight;

  // ∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
  RealMatrix<16, 16> compressibility_effect = (lambda) * ((dyUy ^ dxUx) + (dxUx ^ dyUy)) * integration_weight;

  // ∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
  RealMatrix<16, 16> shear_energy = (mu) * ((dxUy + dyUx) ^ (dyUx + dxUy)) * integration_weight;

  return (normal_strain_energy + compressibility_effect + shear_energy);
}

ARCCORE_HOST_DEVICE RealMatrix<16, 16>
computeElementMatrixQuad8Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const Accelerator::VariableNodeReal3InView& node_coord,
                            Real lambda, Real mu)
{
  // Gauss coordinates and their weights.
  constexpr Real gauss_points[3][2] = { { -0.77459666924148337704, 5.0 / 9.0 },
                                        { 0.0, 8.0 / 9.0 },
                                        { 0.77459666924148337704, 5.0 / 9.0 } };
  RealMatrix<16, 16> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad8Gpu(cell_lid, cell_node, node_coord, xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      element_matrix += computeElementMatrixQuad8Base(gp_info.dN_dx, gp_info.dN_dy, integration_weight, lambda, mu);
    }
  }

  return element_matrix;
}

ARCCORE_HOST_DEVICE RealMatrix<2, 16>
computeElementVectorQuad8Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const Accelerator::VariableNodeReal3InView& node_coord,
                            Real lambda, Real mu, Int32 row_node)
{
  // Gauss coordinates and their weights.
  constexpr Real gauss_points[3][2] = { { -0.77459666924148337704, 5.0 / 9.0 },
                                        { 0.0, 8.0 / 9.0 },
                                        { 0.77459666924148337704, 5.0 / 9.0 } };
  const Real normal_coefficient = lambda + 2 * mu;
  RealMatrix<2, 16> element_rows;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad8Gpu(cell_lid, cell_node, node_coord, xi, eta);
      const Real weight = weight_xi * weight_eta * gp_info.det_j;
      const Real dx_i = gp_info.dN_dx(row_node);
      const Real dy_i = gp_info.dN_dy(row_node);

      // Integrate the x and y rows for this test node.
      for (Int32 col_node = 0; col_node < 8; ++col_node) {
        const Int32 col = 2 * col_node;
        const Real xx = dx_i * gp_info.dN_dx(col_node);
        const Real xy = dx_i * gp_info.dN_dy(col_node);
        const Real yx = dy_i * gp_info.dN_dx(col_node);
        const Real yy = dy_i * gp_info.dN_dy(col_node);

        element_rows(0, col) += (normal_coefficient * xx + mu * yy) * weight;
        element_rows(0, col + 1) += (lambda * xy + mu * yx) * weight;
        element_rows(1, col) += (lambda * yx + mu * xy) * weight;
        element_rows(1, col + 1) += (normal_coefficient * yy + mu * xx) * weight;
      }
    }
  }

  return element_rows;
}

RealMatrix<16, 16> FemModuleElasticity::_computeElementMatrixQuad8(Cell cell)
{
  // Gauss coordinates and their weights.
  constexpr Real gauss_points[3][2] = { { -0.77459666924148337704, 5.0 / 9.0 },
                                        { 0.0, 8.0 / 9.0 },
                                        { 0.77459666924148337704, 5.0 / 9.0 } };
  RealMatrix<16, 16> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = ArcaneFemFunctions::FeOperation2D::computeGradientsAndJacobianQuad8(cell, m_node_coord, xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      element_matrix += computeElementMatrixQuad8Base(gp_info.dN_dx, gp_info.dN_dy, integration_weight, lambda, mu);
    }
  }

  return element_matrix;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the element matrix for a quadrilateral element (QUAD9, ℙ2 FE).
 *
 * Theory:
 *
 *   a(𝐮,𝐯) = ∫∫ σ(𝐮):ε(𝐯)dΩ     with  𝐮 = (𝑢𝑥,𝑢𝑦) and 𝐯 = (𝑣𝑥,𝑣𝑦)
 *   σ(𝐮) is stress tensor       with  σᵢⱼ = λδᵢⱼεₖₖ + 2μεᵢⱼ
 *   ε(𝐯) is strain tensor       with  εᵢⱼ = 0.5 (∂𝑣ᵢ/∂xⱼ + ∂𝑣ⱼ/∂xᵢ)
 *
 *   the bilinear integral expands to
 *
 *      a(𝐮,𝐯) = ∫∫ [σ_𝑥𝑥ε_𝑥𝑥 + σ_𝑦𝑦ε_𝑦𝑦 + 2σ_𝑥𝑦ε_𝑥𝑦]dΩ
 *
 *   this further expands to
 *
 *      a(𝐮,𝐯) =   ∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
 *               + ∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
 *
 *   - The first term is "normal strain energy"
 *   - The second term is "compressibility effect"
 *   - The third term is "shear energy"
 *
 * Steps involved:
 * 1. Define Gauss points (3x3) and weights.
 * 2. Loop over Gauss points to compute the gradients in physical space
 *    and the determinant of the Jacobian, via computeGradientsAndJacobianQuad9.
 * 3. Compute the integration weight.
 * 4. Assemble the element matrix using the computed gradients.
 *
 * @param cell The cell for which the element matrix is computed.
 * @return The computed element matrix.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE RealMatrix<18, 18> computeElementMatrixQuad9Base(
const RealVector<9>& dxu, const RealVector<9>& dyu, Real integration_weight, Real lambda, Real mu)
{
  // Create displacement gradient vectors for x and y components
  // For quad9: 9 nodes × 2 DOF = 18 total DOF
  // Pattern: [u1x, u1y, u2x, u2y, ..., u9x, u9y]
  RealVector<18> dxUx = {{ dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3), 0.,
                            dxu(4), 0., dxu(5), 0., dxu(6), 0., dxu(7), 0., dxu(8), 0. }};
  RealVector<18> dyUx = {{ dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3), 0.,
                            dyu(4), 0., dyu(5), 0., dyu(6), 0., dyu(7), 0., dyu(8), 0. }};
  RealVector<18> dxUy = {{ 0., dxu(0), 0., dxu(1), 0., dxu(2), 0., dxu(3),
                            0., dxu(4), 0., dxu(5), 0., dxu(6), 0., dxu(7), 0., dxu(8) }};
  RealVector<18> dyUy = {{ 0., dyu(0), 0., dyu(1), 0., dyu(2), 0., dyu(3),
                            0., dyu(4), 0., dyu(5), 0., dyu(6), 0., dyu(7), 0., dyu(8) }};

  // ∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦)
  RealMatrix<18, 18> normal_strain_energy = (lambda + 2 * mu) * ((dxUx ^ dxUx) + (dyUy ^ dyUy)) * integration_weight;

  // ∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦)
  RealMatrix<18, 18> compressibility_effect = (lambda) * ((dyUy ^ dxUx) + (dxUx ^ dyUy)) * integration_weight;

  // ∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)
  RealMatrix<18, 18> shear_energy = (mu) * ((dxUy + dyUx) ^ (dyUx + dxUy)) * integration_weight;

  return (normal_strain_energy + compressibility_effect + shear_energy);
}

ARCCORE_HOST_DEVICE RealMatrix<18, 18>
computeElementMatrixQuad9Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const Accelerator::VariableNodeReal3InView& node_coord,
                            Real lambda, Real mu)
{
  // Gauss coordinates and their weights.
  constexpr Real gauss_points[3][2] = { { -0.77459666924148337704, 5.0 / 9.0 },
                                        { 0.0, 8.0 / 9.0 },
                                        { 0.77459666924148337704, 5.0 / 9.0 } };
  RealMatrix<18, 18> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad9Gpu(cell_lid, cell_node, node_coord, xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      element_matrix += computeElementMatrixQuad9Base(gp_info.dN_dx, gp_info.dN_dy, integration_weight, lambda, mu);
    }
  }

  return element_matrix;
}

ARCCORE_HOST_DEVICE RealMatrix<2, 18>
computeElementVectorQuad9Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cell_node,
                            const Accelerator::VariableNodeReal3InView& node_coord,
                            Real lambda, Real mu, Int32 row_node)
{
  // Gauss coordinates and their weights.
  constexpr Real gauss_points[3][2] = { { -0.77459666924148337704, 5.0 / 9.0 },
                                        { 0.0, 8.0 / 9.0 },
                                        { 0.77459666924148337704, 5.0 / 9.0 } };
  const Real normal_coefficient = lambda + 2 * mu;
  RealMatrix<2, 18> element_rows;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = FemUtils::Gpu::FeOperation2D::computeGradientsAndJacobianQuad9Gpu(cell_lid, cell_node, node_coord, xi, eta);
      const Real weight = weight_xi * weight_eta * gp_info.det_j;
      const Real dx_i = gp_info.dN_dx(row_node);
      const Real dy_i = gp_info.dN_dy(row_node);

      // Integrate the x and y rows for this test node.
      for (Int32 col_node = 0; col_node < 9; ++col_node) {
        const Int32 col = 2 * col_node;
        const Real xx = dx_i * gp_info.dN_dx(col_node);
        const Real xy = dx_i * gp_info.dN_dy(col_node);
        const Real yx = dy_i * gp_info.dN_dx(col_node);
        const Real yy = dy_i * gp_info.dN_dy(col_node);

        element_rows(0, col) += (normal_coefficient * xx + mu * yy) * weight;
        element_rows(0, col + 1) += (lambda * xy + mu * yx) * weight;
        element_rows(1, col) += (lambda * yx + mu * xy) * weight;
        element_rows(1, col + 1) += (normal_coefficient * yy + mu * xx) * weight;
      }
    }
  }

  return element_rows;
}

RealMatrix<18, 18> FemModuleElasticity::_computeElementMatrixQuad9(Cell cell)
{
  // Gauss coordinates and their weights.
  constexpr Real gauss_points[3][2] = { { -0.77459666924148337704, 5.0 / 9.0 },
                                        { 0.0, 8.0 / 9.0 },
                                        { 0.77459666924148337704, 5.0 / 9.0 } };
  RealMatrix<18, 18> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      const auto gp_info = ArcaneFemFunctions::FeOperation2D::computeGradientsAndJacobianQuad9(cell, m_node_coord, xi, eta);
      const Real integration_weight = weight_xi * weight_eta * gp_info.det_j;
      element_matrix += computeElementMatrixQuad9Base(gp_info.dN_dx, gp_info.dN_dy, integration_weight, lambda, mu);
    }
  }

  return element_matrix;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the element matrix for an eight-node hexahedral element (HEXA8, ℙ1 FE).
 *
 * Theory:
 *
 *   a(𝐮,𝐯) = ∫∫∫ [σ(𝐮):ε(𝐯)dΩ    with  𝐮 = (𝑢𝑥, 𝑢𝑦, 𝑢𝑧) and 𝐯 = (𝑣𝑥, 𝑣𝑦, 𝑣𝑧)
 *
 * where:
 *
 *   σ(𝐮) is stress tensor       with  σᵢⱼ = λδᵢⱼεₖₖ + 2μεᵢⱼ
 *   ε(𝐯) is strain tensor       with  εᵢⱼ = 0.5 (∂𝑣ᵢ/∂xⱼ + ∂𝑣ⱼ/∂xᵢ)
 *
 *   the bilinear integral expands to
 *
 *      a(𝐮,𝐯) = ∫∫∫ [σ_𝑥𝑥ε_𝑥𝑥 + σ_𝑦𝑦ε_𝑦𝑦 + σ_𝑧𝑧ε_𝑧𝑧 + 2σ_𝑥𝑦ε_𝑥𝑦 + 2σ_𝑦𝑧ε_𝑦𝑧 + 2σ_𝑧𝑥ε_𝑧𝑥]dΩ
 *
 *   this further expands to
 *
 *      a(𝐮,𝐯) =   ∫∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑧/∂𝑧)
 *               + ∫∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑧/∂𝑧 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑧/∂𝑧 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑦/∂𝑦 )
 *               + ∫∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥) + μ(∂𝑢𝑧/∂𝑦 + ∂𝑢𝑦/∂𝑧)(∂𝑣𝑦/∂𝑧 + ∂𝑣𝑧/∂𝑦) + μ(∂𝑢𝑥/∂𝑧 + ∂𝑢𝑧/∂𝑥)(∂𝑣𝑧/∂𝑥 + ∂𝑣𝑥/∂𝑧)
 *
 *   - The first term is "normal strain energy"
 *   - The second term is "compressibility effect"
 *   - The third term is "shear energy"
 *
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE RealMatrix<24, 24> computeElementMatrixHexa8Base(
const RealVector<8>& dxu, const RealVector<8>& dyu, const RealVector<8>& dzu,
Real integration_weight, Real lambda, Real mu)
{

  // Create displacement gradient vectors for x, y, z components
  // For hex8: 8 nodes × 3 DOF = 24 total DOF
  // Pattern: [u1x, u1y, u1z, u2x, u2y, u2z, u3x, u3y, u3z, ..., u8x, u8y, u8z]

  // X-displacement gradients
  RealVector<24> dxUx = { { dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3), 0., 0.,
                            dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7), 0., 0. } };
  RealVector<24> dyUx = { { dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3), 0., 0.,
                            dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7), 0., 0. } };
  RealVector<24> dzUx = { { dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3), 0., 0.,
                            dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7), 0., 0. } };

  // Y-displacement gradients
  RealVector<24> dxUy = { { 0., dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3), 0.,
                            0., dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7), 0. } };
  RealVector<24> dyUy = { { 0., dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3), 0.,
                            0., dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7), 0. } };
  RealVector<24> dzUy = { { 0., dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3), 0.,
                            0., dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7), 0. } };

  // Z-displacement gradients
  RealVector<24> dxUz = { { 0., 0., dxu(0), 0., 0., dxu(1), 0., 0., dxu(2), 0., 0., dxu(3),
                            0., 0., dxu(4), 0., 0., dxu(5), 0., 0., dxu(6), 0., 0., dxu(7) } };
  RealVector<24> dyUz = { { 0., 0., dyu(0), 0., 0., dyu(1), 0., 0., dyu(2), 0., 0., dyu(3),
                            0., 0., dyu(4), 0., 0., dyu(5), 0., 0., dyu(6), 0., 0., dyu(7) } };
  RealVector<24> dzUz = { { 0., 0., dzu(0), 0., 0., dzu(1), 0., 0., dzu(2), 0., 0., dzu(3),
                            0., 0., dzu(4), 0., 0., dzu(5), 0., 0., dzu(6), 0., 0., dzu(7) } };

  // Normal strain energy terms: ∫∫∫ (λ+2μ)(∂𝑢𝑥/∂𝑥 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑧/∂𝑧)
  RealMatrix<24, 24> normal_strain_energy = (lambda + 2 * mu) *
  ((dxUx ^ dxUx) + (dyUy ^ dyUy) + (dzUz ^ dzUz)) * integration_weight;

  // Compressibility effects: ∫∫∫ λ(∂𝑢𝑦/∂𝑦 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑥/∂𝑥 + ∂𝑢𝑥/∂𝑥 ∂𝑣𝑧/∂𝑧 + ∂𝑢𝑦/∂𝑦 ∂𝑣𝑧/∂𝑧 + ∂𝑢𝑧/∂𝑧 ∂𝑣𝑦/∂𝑦 )
  RealMatrix<24, 24> compressibility_effect = lambda *
  ((dxUx ^ (dyUy + dzUz)) + (dyUy ^ (dxUx + dzUz)) + (dzUz ^ (dxUx + dyUy))) * integration_weight;

  // Shear energy terms: ∫∫∫ μ(∂𝑢𝑦/∂𝑥 + ∂𝑢𝑥/∂𝑦)(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥) +
  //                         μ(∂𝑢𝑧/∂𝑦 + ∂𝑢𝑦/∂𝑧)(∂𝑣𝑦/∂𝑧 + ∂𝑣𝑧/∂𝑦) +
  //                         μ(∂𝑢𝑥/∂𝑧 + ∂𝑢𝑧/∂𝑥)(∂𝑣𝑧/∂𝑥 + ∂𝑣𝑥/∂𝑧)
  RealMatrix<24, 24> shear_energy = mu * (((dyUx + dxUy) ^ (dyUx + dxUy)) + ((dzUx + dxUz) ^ (dzUx + dxUz)) + ((dzUy + dyUz) ^ (dzUy + dyUz))) *
  integration_weight;

  return (normal_strain_energy + compressibility_effect + shear_energy);
}

ARCCORE_HOST_DEVICE RealMatrix<24, 24>
computeElementMatrixHexa8Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cn_cv,
                            const Accelerator::VariableNodeReal3InView& in_node_coord,
                            Real lambda, Real mu)
{
  // The weights of the 2x2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<24, 24> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      for (const auto& [zeta, weight_zeta] : gauss_points) {
        const auto gp_info = Arcane::FemUtils::Gpu::FeOperation3D::computeGradientsAndJacobianHexa8Gpu(cell_lid, cn_cv, in_node_coord, xi, eta, zeta);
        const Real integration_weight = weight_xi * weight_eta * weight_zeta * gp_info.det_j;
        element_matrix += computeElementMatrixHexa8Base(gp_info.dN_dx, gp_info.dN_dy, gp_info.dN_dz, integration_weight, lambda, mu);
      }
    }
  }

  return element_matrix;
}

ARCCORE_HOST_DEVICE RealMatrix<3, 24>
computeElementVectorHexa8Gpu(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cn_cv,
                            const Accelerator::VariableNodeReal3InView& in_node_coord,
                            Real lambda, Real mu, Int32 row_node)
{
  // The weights of the 2x2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<3, 24> element_rows;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      for (const auto& [zeta, weight_zeta] : gauss_points) {
        const auto gp_info = Arcane::FemUtils::Gpu::FeOperation3D::computeGradientsAndJacobianHexa8Gpu(cell_lid, cn_cv, in_node_coord, xi, eta, zeta);
        const auto& dxu = gp_info.dN_dx;
        const auto& dyu = gp_info.dN_dy;
        const auto& dzu = gp_info.dN_dz;
        const Real integration_weight = weight_xi * weight_eta * weight_zeta * gp_info.det_j;

        // Test function derivatives at the row node.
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

        // (λ+2μ)(∂𝑣𝑥/∂𝑥 ∂𝑢𝑥/∂𝑥 + ∂𝑣𝑦/∂𝑦 ∂𝑢𝑦/∂𝑦 + ∂𝑣𝑧/∂𝑧 ∂𝑢𝑧/∂𝑧)
        const RealVector<24> normal_strain_energy_x = ((lambda + 2 * mu) * dx) * dxUx;
        const RealVector<24> normal_strain_energy_y = ((lambda + 2 * mu) * dy) * dyUy;
        const RealVector<24> normal_strain_energy_z = ((lambda + 2 * mu) * dz) * dzUz;

        // λ[∂𝑣𝑥/∂𝑥 (∂𝑢𝑦/∂𝑦 + ∂𝑢𝑧/∂𝑧) + ∂𝑣𝑦/∂𝑦 (∂𝑢𝑥/∂𝑥 + ∂𝑢𝑧/∂𝑧) + ∂𝑣𝑧/∂𝑧 (∂𝑢𝑥/∂𝑥 + ∂𝑢𝑦/∂𝑦)]
        const RealVector<24> compressibility_effect_x = (lambda * dx) * (dyUy + dzUz);
        const RealVector<24> compressibility_effect_y = (lambda * dy) * (dxUx + dzUz);
        const RealVector<24> compressibility_effect_z = (lambda * dz) * (dxUx + dyUy);

        // μ[(∂𝑣𝑥/∂𝑦 + ∂𝑣𝑦/∂𝑥)(∂𝑢𝑥/∂𝑦 + ∂𝑢𝑦/∂𝑥) + (∂𝑣𝑥/∂𝑧 + ∂𝑣𝑧/∂𝑥)(∂𝑢𝑥/∂𝑧 + ∂𝑢𝑧/∂𝑥) + (∂𝑣𝑦/∂𝑧 + ∂𝑣𝑧/∂𝑦)(∂𝑢𝑦/∂𝑧 + ∂𝑢𝑧/∂𝑦)]
        const RealVector<24> shear_gradient_xy = dyUx + dxUy;
        const RealVector<24> shear_gradient_xz = dzUx + dxUz;
        const RealVector<24> shear_gradient_yz = dzUy + dyUz;
        const RealVector<24> shear_energy_x = mu * (dy * shear_gradient_xy + dz * shear_gradient_xz);
        const RealVector<24> shear_energy_y = mu * (dx * shear_gradient_xy + dz * shear_gradient_yz);
        const RealVector<24> shear_energy_z = mu * (dx * shear_gradient_xz + dy * shear_gradient_yz);

        const RealVector<24> result_x = (normal_strain_energy_x + compressibility_effect_x + shear_energy_x) * integration_weight;
        const RealVector<24> result_y = (normal_strain_energy_y + compressibility_effect_y + shear_energy_y) * integration_weight;
        const RealVector<24> result_z = (normal_strain_energy_z + compressibility_effect_z + shear_energy_z) * integration_weight;
        element_rows += RealMatrix<3, 24>(result_x, result_y, result_z);
      }
    }
  }

  return element_rows;
}

RealMatrix<24, 24> FemModuleElasticity::_computeElementMatrixHexa8(Cell cell)
{
  // The weights of the 2x2x2 Gauss quadrature are all one.
  constexpr Real gauss_points[2][2] = { { -M_SQRT1_3, 1.0 },
                                        { M_SQRT1_3, 1.0 } };
  RealMatrix<24, 24> element_matrix;

  for (const auto& [xi, weight_xi] : gauss_points) {
    for (const auto& [eta, weight_eta] : gauss_points) {
      for (const auto& [zeta, weight_zeta] : gauss_points) {
        const auto gp_info = ArcaneFemFunctions::FeOperation3D::computeGradientsAndJacobianHexa8(cell, m_node_coord, xi, eta, zeta);
        const Real integration_weight = weight_xi * weight_eta * weight_zeta * gp_info.det_j;
        element_matrix += computeElementMatrixHexa8Base(gp_info.dN_dx, gp_info.dN_dy, gp_info.dN_dz, integration_weight, lambda, mu);
      }
    }
  }

  return element_matrix;
}
