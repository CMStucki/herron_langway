# run_all.sh

echo "Present day density profiles"
python herron_langway.py DC
python herron_langway.py LDC

echo "Paleo LID"
python hl_paleo.py

echo "Sensitivity test"
python hl_sensitivity_test.py