# From https://github.com/trevismd/statannotations-tutorials/blob/main/Tutorial_1/Statannotations-Tutorial-1.ipynb
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

# A few helper functions:
from stat_annotation_utils import *

import numpy as np
from scipy.stats import mannwhitneyu, normaltest

from statannotations.Annotator import Annotator


dataset = pd.read_csv('../Kickstarter_projects_data/kickstarter_projects.csv')
print("Head:",dataset.head())

l=list(dataset.Category.unique())

print("list:",l)

tech = dataset.loc[(dataset.Category=='Technology'), :]
print_n_projects(tech, 'Technology')
print_projects_by(tech, 'ID', 'count')


# List of tech subcategories, sorted by sum of project Goals
print_projects_by(tech, "Goal", "sum")

rfs = tech.loc[(tech.Subcategory.isin(("Robots", "Flight", "Sound"))), :]

print_n_projects(rfs, "rfs")



subcat_palette = sns.dark_palette("#8BF", reverse=True, n_colors=5)
states_palette = sns.color_palette("YlGnBu", n_colors=5)

states_order = ["Successful", "Failed", "Live", "Suspended", "Canceled"]
subcat_order = ['Robots', 'Flight', 'Sound']




#PLOT 1
with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    sns.boxplot(ax=ax, data=rfs, x='Subcategory', y='Goal', palette=subcat_palette,
                order=subcat_order)

    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1.png", bbox_inches='tight')


#PLOT 2

with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, data=rfs, x='State', y='Goal', palette=states_palette,
                order=states_order)

    label_plot_for_states(ax)
    plt.savefig("../Kickstarter_projects_data/plot2.png", bbox_inches='tight')







robots = rfs.loc[(rfs.Subcategory == "Robots"), "Goal"].values
flight = rfs.loc[(rfs.Subcategory == "Flight"), "Goal"].values
sound = rfs.loc[(rfs.Subcategory == "Sound"), "Goal"].values

log_robots = np.log(robots)
log_flight = np.log(flight)
log_sound = np.log(sound)

describe_array(robots, "Robots")
describe_array(flight, "Flight")
describe_array(sound, "Sound")
print()
describe_array(log_robots, "Log(Robots)")
describe_array(log_flight, "Log(Flight)")
describe_array(log_sound, "Log(Sound)")



print("Robots: ", normaltest(robots).pvalue)
print("Flight: ", normaltest(flight).pvalue)
print("Sound: ", normaltest(sound).pvalue)
print()
print("Log(robots): ", normaltest(log_robots).pvalue)
print("Log(Flight): ", normaltest(log_flight).pvalue)
print("Log(Sound): ", normaltest(log_sound).pvalue)



# pvalues with scipy:
stat_results = [mannwhitneyu(robots, flight, alternative="two-sided"),
                mannwhitneyu(flight, sound, alternative="two-sided"),
                mannwhitneyu(robots, sound, alternative="two-sided")]

print("Robots vs Flight: ", stat_results[0])
print("Flight vs Sound: ", stat_results[1])
print("robots vs Sound: ", stat_results[2])

pvalues = [result.pvalue for result in stat_results]


# Putting the parameters in a dictionary avoids code duplication
# since we use the same for `sns.boxplot` and `Annotator` calls
plotting_parameters = {
    'data':    rfs,
    'x':       'Subcategory',
    'y':       'Goal',
    'order':   subcat_order,
    'palette': subcat_palette,
}

pairs = [('Robots', 'Flight'),
         ('Flight', 'Sound'),
         ('Robots', 'Sound')]

formatted_pvalues = [f"p={p:.2e}" for p in pvalues]

with sns.plotting_context('notebook', font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(**plotting_parameters)

    # Add annotations
    annotator = Annotator(ax, pairs, **plotting_parameters)
    annotator.set_custom_annotations(formatted_pvalues)
    annotator.annotate()

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A.png", bbox_inches='tight')
    # #plt.show()

with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **plotting_parameters)

    # Add annotations
    annotator = Annotator(ax, pairs, **plotting_parameters)
    annotator.set_pvalues(pvalues)
    annotator.annotate()

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A1.png", bbox_inches='tight')
    # #plt.show()



with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **plotting_parameters)

    # Add annotations
    annotator = Annotator(ax, pairs, **plotting_parameters)
    annotator.configure(text_format="simple")
    annotator.set_pvalues(pvalues).annotate()

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A2.png", bbox_inches='tight')
    #plt.show()




with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **plotting_parameters)

    # Add annotations
    annotator.new_plot(ax, **plotting_parameters)  # Same pairs and data, we can keep the annotator
    annotator.configure(test_short_name="MWW")     # text_format is still simple
    annotator.set_pvalues_and_annotate(pvalues)    # in one function call

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A3.png", bbox_inches='tight')






with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **plotting_parameters)

    # Add annotations
    annotator.new_plot(ax, **plotting_parameters)    # Same pairs and data, we can keep the annotator
    annotator.configure(text_offset=3, verbose=0)  # Disabling printed output as it is the same
    annotator.set_pvalues(pvalues)                   # Now, test_short_name is also remembered
    annotator.annotate()

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A4.png", bbox_inches='tight')






with sns.plotting_context('notebook', font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **plotting_parameters)

    # Add annotations
    annotator.new_plot(ax, pairs=pairs, **plotting_parameters)
    annotator.configure(test='Mann-Whitney', verbose=True).apply_and_annotate()

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A5.png", bbox_inches='tight')
    # plt.show()





# There is also the "full" format for annotations

with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **plotting_parameters)

    # Add annotations
    annotator.new_plot(ax, **plotting_parameters)
    annotator.configure(text_format="full", verbose=False).apply_and_annotate()

    # Label and show
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot1A6.png", bbox_inches='tight')



# Say we're interested in comparing 'Successful', 'Failed', 'Cancelled' and 'Live' states

values = rfs.loc[(rfs.State == "Successful"), "Goal"].values
describe_array(values, "Successful", 18)
print(normaltest(values), "\n")

log_values = np.log(rfs.loc[(rfs.State == "Successful"), "Goal"].values)
describe_array(values, "Log(Successful)", 18)
print(normaltest(log_values))



pairs = [
    ("Successful", "Failed"),
    ("Successful", "Live"),
    ("Failed", "Live"),
    ("Canceled", "Successful"),
    ("Canceled", "Failed"),
    ("Canceled", "Live"),
]

state_plot_params = {
    'data': rfs,
    'x': 'State',
    'y': 'Goal',
    'order': states_order,
    'palette': states_palette
}

with sns.plotting_context('notebook', font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    sns.boxplot(ax=ax, **state_plot_params)

    # Add annotations
    annotator = Annotator(ax, pairs, **state_plot_params)
    annotator.configure(test='Mann-Whitney').apply_and_annotate()

    # Label and show
    label_plot_for_states(ax)
    plt.savefig("../Kickstarter_projects_data/plot2C.png", bbox_inches="tight")

    # plt.show()






# 


with sns.plotting_context('notebook', font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    ax = sns.boxplot(ax=ax,
                     data=rfs,
                     x='Subcategory', y='Goal',
                     order=subcat_order,
                     hue="State",
                     hue_order=states_order,
                     palette=states_palette)

    # Label and show
    add_legend(ax)
    label_plot_for_subcats(ax)   
    plt.savefig("../Kickstarter_projects_data/plot3.png", bbox_inches="tight")


pairs = [
    [('Robots', 'Successful'), ('Robots', 'Failed')],
    [('Flight', 'Successful'), ('Flight', 'Failed')],
    [('Sound', 'Successful'), ('Sound', 'Failed')],

    [('Robots', 'Successful'), ('Robots', 'Live')],
    [('Flight', 'Successful'), ('Flight', 'Live')],
    [('Sound', 'Successful'), ('Sound', 'Live')],

    [('Robots', 'Failed'), ('Robots', 'Live')],
    [('Flight', 'Failed'), ('Flight', 'Live')],
    [('Sound', 'Failed'), ('Sound', 'Live')],
]



hue_plot_params = {
    'data': rfs,
    'x': 'Subcategory',
    'y': 'Goal',
    "order": subcat_order,
    "hue": "State",
    "hue_order": states_order,
    "palette": states_palette
}



#again, putting plot parameters in a dictionary so that we can use it twice, then using the Annotator
with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    ax = sns.boxplot(ax=ax, **hue_plot_params)

    # Add annotations
    annotator = Annotator(ax, pairs, **hue_plot_params)
    annotator.configure(test="Mann-Whitney").apply_and_annotate()

    # Label and show
    add_legend(ax)
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot4.png", bbox_inches="tight")





#again, putting plot parameters in a dictionary so that we can use it twice, then using the Annotator
with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn
    ax = sns.barplot(ax=ax, **hue_plot_params)

    # Add annotations
    annotator = Annotator(ax, pairs, **hue_plot_params)
    annotator.configure(test="Mann-Whitney").apply_and_annotate()

    # Label and show
    add_legend(ax)
    label_plot_for_subcats(ax)
    plt.savefig("../Kickstarter_projects_data/plot4_bar.png", bbox_inches="tight")



#Cleaning bar plots
hue_plot_params2 = {
    'data': rfs,
    'x': 'Subcategory',
    'y': 'Goal',
    "order": subcat_order,
    "hue": "State",
    "hue_order": states_order,
	"capsize":.10,
	"ci":68,
	"zorder":10,
	"edgecolor":"white"

}

with sns.plotting_context("notebook", font_scale=1.4):
    # Create new plot
    ax = get_log_ax()

    # Plot with seaborn

    sns.set_palette(sns.color_palette("colorblind"))
    ax = sns.barplot(ax=ax, **hue_plot_params2)

    # Add annotations
    annotator = Annotator(ax, pairs, **hue_plot_params2)
    annotator.configure(test="Mann-Whitney").apply_and_annotate()

    # Label and show
    add_legend(ax)
    plt.savefig("../Kickstarter_projects_data/plot5.png", bbox_inches="tight")



