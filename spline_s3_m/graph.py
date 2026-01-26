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
            massive_real_f.append(float(real_f))
            massive_f.append(float(f))
    
    return np.array(massive_x), np.array(massive_real_f), np.array(massive_f)

file_address = 'out.txt'
massive_x, massive_real_f, massive_f = read_data(file_address)
massive_error_f = massive_real_f - massive_f


fig, axs = plt.subplots(2, figsize=(6, 6))

axs[0].plot(massive_x, massive_real_f, color = 'blue', label="Точная функция", alpha = 0.6, linewidth = 2)
axs[0].plot(massive_x, massive_f, color = 'red', label="Аппроксимация функции", marker = '+', markersize = 4, alpha = 1, linewidth = 1, markeredgecolor = 'red')
axs[0].set_xlabel('x')
axs[0].set_ylabel('f(x)')
axs[0].set_title(r"Точная функция VS Аппроксимация функции")
axs[0].grid(alpha=0.2, linestyle = '--')
axs[0].legend()

axs[1].plot(massive_x, massive_error_f, color='magenta', label="Ошибка", marker = '+', markersize = 4, alpha = 0.8, linewidth = 1, markeredgecolor = 'red')
axs[1].set_xlabel('x')
axs[1].set_ylabel('real_f(x) - f(x)')
axs[1].set_title(r"Ошибка при апприксимации")
axs[1].grid(alpha=0.2, linestyle = '--')
axs[1].legend()

plt.tight_layout()
plt.savefig("out.pdf")
plt.show()
