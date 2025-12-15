#pragma once
#ifndef SIGNAL_OPERATIONS_H
#define SIGNAL_OPERATIONS_H

#include <complex>
#include <vector>

namespace SignalProcessing
{
    class SignalOperations
    {
    public:
        // Выполняет циклический сдвиг вектора
        void PerformCircularShift(int shiftAmount,
            const std::vector<std::complex<double>>& data,
            std::vector<std::complex<double>>& result);

        // Применяет прореживание (downsampling)
        void ApplyDownsampling(int level,
            const std::vector<std::complex<double>>& data,
            std::vector<std::complex<double>>& result);

        // Применяет интерполяцию (upsampling)
        void ApplyUpsampling(int level,
            const std::vector<std::complex<double>>& data,
            std::vector<std::complex<double>>& result);

        // Вычисляет скалярное произведение
        std::complex<double> ComputeDotProduct(const std::vector<std::complex<double>>& vec1,
            const std::vector<std::complex<double>>& vec2);
    };
}

#endif