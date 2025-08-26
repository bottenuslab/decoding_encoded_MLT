function rf_fsa = refocus_decode(rf,H,reg_param)

%DECODE_MULTILINE - Decode RF channel data from a set of focused 
% transmit beams (SLT or MLT sequences) into the complete data set using the applied focal timings
%
% rf_fsa = decode_multiline(rf,H,reg_param);
%
% Decoding is performed in the frequency domain where Tikhonov Regularization is sused to calculate the nverse of H Matrix in REFoCUS beamforming
%
% INPUTS:
%     rf: RF data - samples x receive channel x transmit event
%     H: REFoCUS H matrix - transmit event x receive channel x samples
%     reg_param: Tikhonov Regularization Parameter
%
% OUTPUTS:
%     rf_fsa: Decoded complete data set (samples x receive channel x transmit element)
%
% Check original REFoCUS codes on GitHub:
% "https://github.com/nbottenus/REFoCUS/tree/master/MATLAB/refocus"

nfft=size(H,3);
[n_samples, n_receives, n_transmits]=size(rf);
n_elements=size(H,2);
    
RF=fft(single(rf),nfft);
RF=permute(RF,[3 2 1]); % (receive channel x transmit element x time sample)
RF_adj=zeros(nfft,n_elements,n_receives,'single');
for j=2:ceil(nfft/2) % only compute half, assume symmetry, skip 0 frequency
    Hi=H(:,:,j);
    smax = norm(Hi,2);
    reg = reg_param*smax*eye(size(H,2));
    Hinv = (Hi'*Hi + reg'*reg)\Hi';
    RF_adj(j,:,:)=Hinv*RF(:,:,j);
end
RF_adj=permute(RF_adj,[1 3 2]);
rf_fsa=ifft(RF_adj,'symmetric');
% Trim back to original number of time samples
rf_fsa=rf_fsa(1:n_samples,:,:);