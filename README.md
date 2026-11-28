Multi-User MIMO-OFDM Receiver & Beamforming Evaluation (MATLAB)

Implements a multi-user MIMO-OFDM baseband receiver chain across coherence blocks, comparing channel estimation and linear beamforming techniques on 16-QAM signals with audio reconstruction:
- OFDM demodulation and channel estimation: Removes cyclic prefix, transforms blocks to the frequency domain (demod_ofdm_block), and estimates per-subcarrier channels from orthogonal DFT pilots using Least Squares (LS) and MMSE estimators.
- Multi-user beamforming: Evaluates Matched Filter / MRC, Zero Forcing (ZF), biased MMSE, and unbiased MMSE receivers across subcarriers and coherence intervals.
- Performance metrics and audio recovery: Computes per-user BER, SER, and post-processing SNR, maps 16-QAM codewords back to 8-bit audio samples (qam16_to_audio8bit), and exports WAV files.

Requirements:
- MATLAB (Communications Toolbox for qammod, qamdemod, de2bi)
- Input dataset (signals_input.mat containing xmimo)
