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
    interest: float = 0.038 # currently only supports various constant rates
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

plt.rcParams.update({'font.family' : 'Times New Roman'})
fig,ax = plt.subplots(2,3,figsize=(10,6),layout="constrained")

def plot_results(results_list):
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
    plt.show()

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

mshocks = {
    11: 12000,   # maternity leave year 1
    12: 15000,   # part-time return
    13: 22000,  # ramp-up
}

hundredk = linear_income(35000,100000,25)
eightyk = linear_income(28000,80000,25)

high_earner = career_path(35000, 4000, 100000)
midhigh_earner = career_path(32000, 3200, 80000)
mid_earner = career_path(28000, 2500, 65000)
lower_earner = career_path(25000, 1500, 45000) #nb still graduate

m_high_earner = career_path(35000, 4000, 100000,mshocks)
m_midhigh_earner = career_path(32000, 3200, 80000,mshocks)
m_mid_earner = career_path(28000, 2500, 65000,mshocks)
m_lower_earner = career_path(25000, 1500, 45000,mshocks) #nb still graduate

rm_high_earner = career_path(35000, 4000, 95000,mshocks)
rm_midhigh_earner = career_path(32000, 3200, 75000,mshocks)
rm_mid_earner = career_path(28000, 2500, 60000,mshocks)
rm_lower_earner = career_path(25000, 1500, 42000,mshocks) #nb still graduate

# Interest gen funcs
# def RPI(y):
    # return 0.038

# def sin_interest(y, A=0.01, T=0.3):
    # return 0.038 + A*math.sin(math.pi*T*y)

# Scenarios
# name, [income], degree_years = 4, yearly_loan = 20620, interest(), repayment_rate = 0.09, threshold = 25000
# Scenario("9%", hundredk, 4),
scenarios = [
    Scenario("High", high_earner, 4),
    Scenario("Mid-high", midhigh_earner, 4),
    Scenario("Mid", mid_earner, 4),
    Scenario("Lower", lower_earner, 4),
    Scenario("High + 1M", m_high_earner, 4),
    Scenario("Mid-high + 1M", m_midhigh_earner, 4),
    Scenario("Mid + 1M", m_mid_earner, 4),
    Scenario("Lower + 1M", m_lower_earner, 4),
]

plot_results([simulate(s) for s in scenarios])
