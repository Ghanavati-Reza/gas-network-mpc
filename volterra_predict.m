function y_pred = volterra_predict(U_hist, volterra)
% U_hist: [p_mem x nu] most recent control inputs (latest last)
p = volterra.p_mem; nu = volterra.nu; ny = volterra.ny;
y_pred = volterra.bias(:);
for o = 1:ny
  for i = 1:p
    y_pred(o) = y_pred(o) + volterra.H1{o}(i,:) * U_hist(p+1-i,:)';
  end
  for i = 1:p
    for j = i:p
      y_pred(o) = y_pred(o) + U_hist(p+1-i,:) * squeeze(volterra.H2{o}(:,:,i,j)) * U_hist(p+1-j,:)';
    end
  end
end
end
