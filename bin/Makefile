#OPTIONS
FLAGS = -DMDP -DMOVINGSOURCE -Dperiodic_BC #-DDIAG -DPRINTBELIEF

#COMPILER
CC = g++
CFLAGS  = -O3 -std=c++11 
#CFLAGS  = -fsanitize=address  -Wall -O0 -g   #debug
CFLAGS += -lgsl -lgslcblas -lm #-static
# -I/opt/homebrew/include -L/opt/homebrew/lib 
#-I/opt/local/include  -L/opt/local/lib -lgsl -lgslcblas -lm

#FILES
INCLUDES =

default: search post

search: ../src/main.cc
	${CC} -o multiagent_search ../src/main.cc ${CFLAGS} ${INCLUDES} ${FLAGS}

clean:
	rm -rf *.o 
	@echo "Cleaned."

post:
	@echo "compiled"
	@echo "output is: multiagent_search"

