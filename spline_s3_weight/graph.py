import matplotlib.pyplot as plt
import numpy as np
import math as m

def read_data(file_address):
    massive_x = []
    massive_real_f = []
    massive_f = []
    
    with open(file_address, 'r') as file:
        for line in file:
            x, real_f, f= line.strip().split()
            massive_x.append(float(x))
            if real_f == 'nan':
                massive_real_f.append(np.nan)  
            else:
                massive_real_f.append(float(real_f))
            massive_f.append(float(f))
    
    return np.array(massive_x), np.array(massive_real_f), np.array(massive_f)

file_address = 'out_0.txt'
massive_x, massive_real_f, massive_f_0 = read_data(file_address)

file_address = 'out_1.txt'
massive_x, massive_real_f, massive_f_1 = read_data(file_address)

# Создаем маски для известных и неизвестных значений реальной функции
known_mask = ~np.isnan(massive_real_f)

if np.any(known_mask):
    known_x = massive_x[known_mask]

fig, axs = plt.subplots(2, figsize=(6, 6))

if np.any(known_mask):
    axs[0].plot(known_x, massive_real_f[known_mask], color = 'blue', label="Точная функция", alpha = 0.6, linewidth = 2)
axs[0].plot(massive_x, massive_f_0, color = 'red', label="Аппроксимация функции", marker = '+', markersize = 4, alpha = 1, linewidth = 1, markeredgecolor = 'red')
axs[0].set_xlabel('x')
axs[0].set_ylabel('f(x)')
axs[0].set_title(r"Точная функция VS Аппроксимация функции ДО")
axs[0].grid(alpha=0.2, linestyle = '--')
axs[0].legend()


if np.any(known_mask):
    axs[1].plot(known_x, massive_real_f[known_mask], color = 'blue', label="Точная функция", alpha = 0.6, linewidth = 2)
axs[1].plot(massive_x, massive_f_1, color = 'red', label="Аппроксимация функции", marker = '+', markersize = 4, alpha = 1, linewidth = 1, markeredgecolor = 'red')
axs[1].set_xlabel('x')
axs[1].set_ylabel('f(x)')
axs[1].set_title(r"Точная функция VS Аппроксимация функции ПОСЛЕ")
axs[1].grid(alpha=0.2, linestyle = '--')
axs[1].legend()

plt.tight_layout()
plt.savefig("out.pdf")
plt.show()
