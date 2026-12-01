.PHONY: test web data train

test:
	python tools/dev.py test

web:
	python tools/dev.py web

data:
	python tools/dev.py data

train:
	python tools/dev.py train
