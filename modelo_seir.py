import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt

N = 1000000 
E0, I0, R0 = 10, 1, 0
S0 = N - E0 - I0 - R0
beta = 0.75   # Transmissão
sigma = 1/5.0 # Incubação
gamma = 1/10.0 # Recuperação
t = np.linspace(0, 160, 160)

def deriv(y, t, N, beta, sigma, gamma):
    S, E, I, R = y
    dSdt = -beta * S * I / N
    dEdt = beta * S * I / N - sigma * E
    dIdt = sigma * E - gamma * I
    dRdt = gamma * I
    return dSdt, dEdt, dIdt, dRdt

y0 = S0, E0, I0, R0
ret = odeint(deriv, y0, t, args=(N, beta, sigma, gamma))
S, E, I, R = ret.T

plt.figure(figsize=(10,6))
plt.plot(t, I/1000, 'r', label='Infectados')
plt.plot(t, E/1000, 'y', label='Expostos')
plt.title("Simulação SEIR - Projeto de Epidemiologia")
plt.xlabel("Dias")
plt.ylabel("Pessoas (milhares)")
plt.legend()
plt.grid(True)
plt.savefig('resultado.png')
plt.show()
