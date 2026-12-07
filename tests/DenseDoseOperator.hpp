#pragma once

/**
 * Shared test-local dense IDoseOperator.
 *
 * These tests exercise the optimizer, not the dose engine, so a plain row-major weight->dose
 * map stands in for the (removed with M4) stored-Dij operator. Header-only; include from
 * tests/optimization/.
 */

#include "dose/IDoseOperator.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

class DenseDoseOperator : public optirad::IDoseOperator {
public:
    DenseDoseOperator(size_t numVoxels, size_t numBixels)
        : m_numVoxels(numVoxels), m_numBixels(numBixels), m_matrix(numVoxels * numBixels, 0.0) {}

    void setValue(size_t voxel, size_t bixel, double value) { m_matrix[voxel * m_numBixels + bixel] = value; }
    double value(size_t voxel, size_t bixel) const { return m_matrix[voxel * m_numBixels + bixel]; }

    size_t getNumVoxels() const override { return m_numVoxels; }
    size_t getNumBixels() const override { return m_numBixels; }

    std::vector<double> computeDose(const std::vector<double>& weights) const override {
        std::vector<double> dose(m_numVoxels, 0.0);
        for (size_t v = 0; v < m_numVoxels; ++v)
            for (size_t b = 0; b < m_numBixels; ++b) dose[v] += m_matrix[v * m_numBixels + b] * weights[b];
        return dose;
    }

    void accumulateTransposeProduct(const std::vector<double>& voxelGrad,
                                    std::vector<double>& grad) const override {
        for (size_t b = 0; b < m_numBixels; ++b)
            for (size_t v = 0; v < m_numVoxels; ++v) grad[b] += m_matrix[v * m_numBixels + b] * voxelGrad[v];
    }

    double getMaxValue() const override {
        double max = 0.0;
        for (double x : m_matrix) max = std::max(max, x);
        return max;
    }
    bool hasAllRows() const override { return true; }
    bool isRowComputed(size_t) const override { return true; }

protected:
    size_t m_numVoxels;
    size_t m_numBixels;
    std::vector<double> m_matrix;
};
