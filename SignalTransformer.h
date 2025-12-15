#pragma once
#ifndef SIGNAL_TRANSFORMER_H
#define SIGNAL_TRANSFORMER_H

#include <vector>
#include <complex>

namespace SignalProcessing
{
    class SignalTransformer
    {
    public:
        // Быстрое преобразование Фурье
        void FastFourierTransform(const std::vector<std::complex<double>>& input,
            std::vector<std::complex<double>>& output);

        // Обратное быстрое преобразование Фурье
        void InverseFastFourierTransform(const std::vector<std::complex<double>>& input,
            std::vector<std::complex<double>>& output);

        // Вычисление свертки
        void ComputeConvolution(const std::vector<std::complex<double>>& vector1,
            const std::vector<std::complex<double>>& vector2,
            std::vector<std::complex<double>>& result);
    };
}

#endif