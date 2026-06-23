'''
TODO: 
- find a better way of displaying details like interest rate on graph
- consider what ot make functions of years
'''
# Plan 5 Student Loan Simulator
# Written by Robert Huxley https://github.com/Preost
import matplotlib.pyplot as plt
from dataclasses import dataclass
from math import sin, pi

@dataclass
class Scenario:
    name: str
    income: list # see income generating functions below
    degree_years: int = 4
    yearly_loan: int = 15000 # 9790 + 10830 # (limited case and maximum)
    interest: float = 0.01 #0.038 # currently only supports various constant rates
    repayment_rate: float = 0.09
    threshold: int = 25000

def simulate(s: Scenario, writeoff_year=41):
    loan = 0
    total_paid = 0
    paid_off_year = "40*"
    loan_data, payment_data, total_paid_data = [], [], []
    for year in range(writeoff_year):
        if year < s.degree_years:
            loan += s.yearly_loan
        loan *= (1 + s.interest)
        if year >= len(s.income):
            current_income = s.income[-1]
        else:
            current_income = s.income[year]
        payment = 0
        if current_income > s.threshold:
            payment = min(s.repayment_rate * (current_income - s.threshold), loan)
            loan -= payment
            total_paid += payment
        if loan <= 0 and paid_off_year == "40*":
            paid_off_year = year
            loan = 0
        loan_data.append(loan)
        payment_data.append(payment)
        total_paid_data.append(total_paid)
    return {
        "name" : s.name,
        "loan" : loan_data,
        "income" : s.income,
        "payments" : payment_data,
        "total_paid" : total_paid_data,
        "paid_off_year" : paid_off_year,
    }

def plot_results(results_list):
    plt.rcParams.update({'font.family' : 'Times New Roman'})
    fig,ax = plt.subplots(2,3,figsize=(10,6),layout="constrained")
    summary = []
    for r in results_list:
        ax[0,0].plot(r["loan"],label=r["name"])
        ax[0,1].plot(r["total_paid"])
        ax[1,0].plot(r["income"])
        ax[1,1].plot(r["payments"])
        summary.append([r["name"], r["paid_off_year"], int(r["total_paid"][-1])])
    title = fig.suptitle("Plan 5 Student Loans: Various vs Years after matriculating")
    title.set_fontsize(20)
    ax[0,0].set_title("Balance Due")
    ax[0,1].set_title("Total Amount Paid")
    ax[1,0].set_title("Modelled Yearly Income")
    ax[1,1].set_title("Amount Paid This Year")
    for a in ax.flat:
        a.set_xlabel("Years (after matriculating)")
        a.set_ylabel("£")
        # a.grid()
        
    ax[0,2].axis("off")
    ax[1,2].axis("off")
    ax[0,2].legend(*ax[0,0].get_legend_handles_labels(), loc="center")
    table = ax[1,2].table(cellText=summary, colLabels=["Scenario", "Years", "Total paid/£"], loc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(10)

# Income gen funcs
def linear_income(start, end, years):
    income = []
    for i in range(years):
        income.append(int(start+(end-start)*(i/(years-1))))
    return income

def career_path(base, growth, peak, shocks=None, years=41):
    income = []
    current = base
    for year in range(years):
        if year < 4:
            income.append(0)
            continue
        current = min(current + growth, peak)
        if shocks and year in shocks:
            current = shocks[year]
        income.append(int(current))
    return income

def career_path_real(base, peak, early=0.08, mid=0.04, late=0.01, slowdown=10, plateau=25, shocks=None, years=41):
    income = []
    current = base
    for year in range(years):
        if year < 4:
            income.append(0)
            continue
        current += (peak-current)*0.02
        if shocks and year in shocks:
            current *= .95
            income.append(shocks[year])
            continue
        if year < slowdown:
            current *= (1 + early)
        elif year < plateau:
            current *= (1 + mid)
        else:
            current *= (1 + late)
        current = min(peak,current)
        income.append(int(current))
    return income

mshocks = { # example of how maternity might affect income
    10: 12000,   # maternity leave year 1
    11: 15000,   # part-time
    12: 15000,   # part-time
    13: 15000,   # part-time
    14: 22000,  # ramp-up
}

hundredk = linear_income(35000,100000,25)
eightyk = linear_income(28000,80000,25)
high_earner = career_path_real(35000, 100000)
midhigh_earner = career_path_real(32000, 80000)
mid_earner = career_path_real(28000, 65000)
lower_earner = career_path_real(25000, 45000)
#
# m_high_earner = career_path_real(35000, 100000, mshocks)
# m_midhigh_earner = career_path_real(32000, 80000, mshocks)
# m_mid_earner = career_path_real(28000, 65000, mshocks)
# m_lower_earner = career_path_real(25000, 45000, mshocks)
#
# rm_high_earner = career_path_real(35000, 90000,mshocks)
# rm_midhigh_earner = career_path_real(32000, 70000,mshocks)
# rm_mid_earner = career_path_real(28000, 60000,mshocks)
# rm_lower_earner = career_path_real(25000, 40000,mshocks)
#
high = career_path_real(35000, 100000, 0.06, 0.035, 0.015, 16, 28)
midhigh = career_path_real(32000, 90000, 0.05, 0.025, 0.012, 15, 25)
mid = career_path_real(28000, 60000, 0.05, 0.025, 0.008, 12, 23)
lower = career_path_real(25000, 42000, 0.04, 0.018, 0.005, 10, 20)

m_midhigh = career_path_real(32000, 90000, 0.05, 0.025, 0.012, 15, 25, mshocks)

# Scenarios
# name, [income], degree_years = 4, yearly_loan = 20620, interest, repayment_rate = 0.09, threshold = 25000
# Scenario("9%", hundredk, interest = 0.09),

# scenarios = [
#     Scenario("High", high_earner),
#     Scenario("Mid-high", midhigh_earner),
#     Scenario("Mid", mid_earner),
#     Scenario("Lower", lower_earner),
#     Scenario("High + 1M", m_high_earner),
#     Scenario("Mid-high + 1M", m_midhigh_earner),
#     Scenario("Mid + 1M", m_mid_earner),
#     Scenario("Lower + 1M", m_lower_earner),
# ]
# plot_results([simulate(s) for s in scenarios])

scenarios80k = [
    Scenario("mh 9790/y", midhigh, yearly_loan = 9790),
    Scenario("mh 15205/y", midhigh, yearly_loan = 9790 + 5415),
    Scenario("mh 20620/y", midhigh, yearly_loan = 9790 + 10830)
]
plot_results([simulate(s) for s in scenarios80k])

scenariosm80k = [
    Scenario("m+mh 9790/y", m_midhigh, yearly_loan = 9790),
    Scenario("m+mh 15205/y", m_midhigh, yearly_loan = 9790 + 5415),
    Scenario("m+mh 20620/y", m_midhigh, yearly_loan = 9790 + 10830)
]
plot_results([simulate(s) for s in scenariosm80k])

plt.show()
