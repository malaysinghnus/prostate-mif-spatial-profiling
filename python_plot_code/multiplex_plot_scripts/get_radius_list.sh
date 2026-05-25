cat log_plots_correlation_cleaned_20221206* | grep "Full " | cut -d ":" -f2- | sort|uniq | grep "r=" |grep Density > t1
cat log_plots_correlation_cleaned_20221206* | grep "Full " | cut -d ":" -f2- | sort|uniq | grep "r=" |grep Distance |grep Nearest > t2
cat log_plots_correlation_cleaned_20221206* | grep "Full " | cut -d ":" -f2- | sort|uniq | grep "r=" |grep Distance |grep -v Nearest  > t3

echo "Done"

#Edit t1 t2 t3 and copy to feature_lists