function spectrum = build_spectrum_from_gamma(gamma)
%BUILD_SPECTRUM_FROM_GAMMA 由 gamma 构造非负空间谱
spectrum = real(gamma(:));
spectrum = max(spectrum, 0);
if max(spectrum) > 0
    spectrum = spectrum / max(spectrum);
end
end
